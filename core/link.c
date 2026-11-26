/*
 * link.c - Waveform chain across the Hammerstein-Wiener black box.
 *
 *   symbols -> g_tx (static) -> [tx bandwidth * water h(t) * rx bandwidth]
 *           -> fading gain -> g_rx (static) -> + signal-dependent noise
 *
 * The bandwidth of both front ends is linear and is counted in the linear
 * block; what is left in g_tx and g_rx is memoryless. The sequence is treated
 * as periodic, so every filter is in steady state and no symbol is discarded.
 *
 * References
 *   Kahn & Barry, Proc. IEEE 85 (1997)        - IM/DD channel and its noise
 *   Ljung, System Identification (1999)       - Hammerstein-Wiener structure
 */
#include "uwoc.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MAX_TAPS 2048

static const uwoc_detector DETECTORS[] = {
    /* Illustrative values for silicon devices near 520 nm. */
    {"pin", "Fotodiodo PIN", 0.30, 1.0, 1.0, 1e-9, 1e-2},
    {"apd", "APD", 0.30, 50.0, 3.2, 1e-9, 1e-4},
    {"sipm", "SiPM", 0.15, 1e6, 1.2, 1.6e-13, 1e-6},
};

const uwoc_detector *uwoc_detector_presets(int *count)
{
    if (count)
        *count = (int)(sizeof DETECTORS / sizeof DETECTORS[0]);
    return DETECTORS;
}

const uwoc_detector *uwoc_detector_find(const char *id)
{
    for (size_t i = 0; i < sizeof DETECTORS / sizeof DETECTORS[0]; i++)
        if (strcmp(DETECTORS[i].id, id) == 0)
            return &DETECTORS[i];
    return NULL;
}

uwoc_link_params uwoc_link_default(void)
{
    uwoc_link_params p;
    memset(&p, 0, sizeof p);
    p.modulation = UWOC_MOD_OOK;
    p.pattern = UWOC_PAT_RANDOM;
    p.bitrate = 1e9;
    p.nsym = 1024;
    p.sps = 16;
    p.ptx_w = 0.05;
    p.mod_index = 0.9;
    p.tx_sat_ratio = 0.0;
    p.tx_bw_hz = 0.0;
    p.rx_bw_hz = 0.0;
    const uwoc_detector *d = uwoc_detector_find("apd");
    p.resp = d->resp;
    p.gain = d->gain;
    p.excess = d->excess;
    p.idark = d->idark;
    p.rx_sat_w = 0.0;
    p.pbg_w = 0.0;
    p.temp_k = 300.0;
    p.rload = 50.0;
    p.seed = 7;
    return p;
}

/* Rapp soft limiter: linear for x << sat, flat at sat. */
static inline double rapp(double x, double sat)
{
    if (sat <= 0.0)
        return x;
    if (x <= 0.0)
        return 0.0;
    double r = x / sat;
    double r4 = r * r * r * r;
    return x / sqrt(sqrt(1.0 + r4));
}

/* One-pole low-pass on a periodic sequence. */
static void lowpass_periodic(double *x, int n, double fc, double dt)
{
    if (fc <= 0.0)
        return;
    double alpha = 1.0 - exp(-2.0 * UWOC_PI * fc * dt);
    double y = x[n - 1];
    /* first pass settles the state, second pass writes */
    for (int i = 0; i < n; i++)
        y += alpha * (x[i] - y);
    for (int i = 0; i < n; i++) {
        y += alpha * (x[i] - y);
        x[i] = y;
    }
}

int uwoc_link_build(const uwoc_link_params *p, const uwoc_mc_result *mc, uwoc_link *lk)
{
    memset(lk, 0, sizeof *lk);
    lk->p = *p;
    lk->levels = p->modulation == UWOC_MOD_PAM4 ? 4 : 2;
    int bits = lk->levels == 4 ? 2 : 1;
    double symrate = p->bitrate / bits;
    int n = p->nsym * p->sps;
    lk->n = n;
    lk->dt = 1.0 / (symrate * p->sps);
    lk->rx_bw = p->rx_bw_hz > 0 ? p->rx_bw_hz : 0.75 * symrate;

    lk->sym = malloc((size_t)p->nsym * sizeof *lk->sym);
    lk->tx = malloc((size_t)n * sizeof *lk->tx);
    lk->u = malloc((size_t)n * sizeof *lk->u);
    double *taps = malloc(MAX_TAPS * sizeof *taps);
    double *tmp = malloc((size_t)n * sizeof *tmp);
    if (!lk->sym || !lk->tx || !lk->u || !taps || !tmp) {
        free(taps);
        free(tmp);
        uwoc_link_free(lk);
        return -1;
    }

    uwoc_rng r;
    uwoc_rng_seed(&r, p->seed);
    for (int k = 0; k < p->nsym; k++) {
        if (p->pattern == UWOC_PAT_PULSE)
            lk->sym[k] = (k % 32 == 8) ? lk->levels - 1 : 0;
        else
            lk->sym[k] = (int)(uwoc_rng_next(&r) >> 40) % lk->levels;
    }

    /* g_tx: drive -> optical power, with soft saturation of the source */
    double sat = p->tx_sat_ratio > 0 ? p->tx_sat_ratio * p->ptx_w : 0.0;
    for (int k = 0; k < p->nsym; k++) {
        double x = 2.0 * lk->sym[k] / (lk->levels - 1) - 1.0;
        double pw = rapp(p->ptx_w * (1.0 + p->mod_index * x), sat);
        for (int s = 0; s < p->sps; s++)
            lk->tx[k * p->sps + s] = pw;
    }

    /* linear block: tx bandwidth, water, rx bandwidth */
    memcpy(tmp, lk->tx, (size_t)n * sizeof *tmp);
    lowpass_periodic(tmp, n, p->tx_bw_hz, lk->dt);
    int nt = uwoc_channel_fir(mc, lk->dt, taps, MAX_TAPS, &lk->taps_lost);
    lk->ntaps = nt;
    for (int i = 0; i < n; i++)
        lk->u[i] = 0.0;
    for (int j = 0; j < nt; j++) {
        double h = taps[j];
        if (h == 0.0)
            continue;
        int sh = j % n;
        for (int i = 0; i < n - sh; i++)
            lk->u[i + sh] += h * tmp[i];
        for (int i = n - sh; i < n; i++)
            lk->u[i + sh - n] += h * tmp[i];
    }
    lowpass_periodic(lk->u, n, lk->rx_bw, lk->dt);

    /* Decision instant: the lag that best aligns the output with the symbols. */
    double best = -INFINITY;
    int best_d = p->sps / 2;
    int span = nt + 4 * p->sps;
    if (span > n)
        span = n;
    double mean_s = 0.0;
    for (int k = 0; k < p->nsym; k++)
        mean_s += lk->sym[k];
    mean_s /= p->nsym;
    for (int d = 0; d < span; d++) {
        double c = 0.0;
        for (int k = 0; k < p->nsym; k++)
            c += (lk->sym[k] - mean_s) * lk->u[(k * p->sps + d) % n];
        if (c > best) {
            best = c;
            best_d = d;
        }
    }
    lk->delay = best_d;

    free(taps);
    free(tmp);
    return 0;
}

void uwoc_link_free(uwoc_link *lk)
{
    free(lk->sym);
    free(lk->tx);
    free(lk->u);
    lk->sym = NULL;
    lk->tx = NULL;
    lk->u = NULL;
}

/* Detector: optical power -> output current and its noise variance. */
static inline double detect(const uwoc_link_params *p, double bw, double popt, double *var)
{
    double pe = rapp(popt + p->pbg_w, p->rx_sat_w);
    double m = p->gain;
    if (var)
        *var = 2.0 * UWOC_Q * m * m * p->excess * (p->resp * pe + p->idark) * bw +
               4.0 * UWOC_KB * p->temp_k * bw / p->rload;
    return m * p->resp * pe;
}

void uwoc_link_detect(const uwoc_link *lk, double fade, double *clean, double *noisy)
{
    const uwoc_link_params *p = &lk->p;
    uwoc_rng r;
    uwoc_rng_seed(&r, p->seed ^ 0x5eed5eedULL);
    /* Unit-variance noise with the spectrum of the receiver filter. */
    double alpha = 1.0 - exp(-2.0 * UWOC_PI * lk->rx_bw * lk->dt);
    double norm = sqrt((2.0 - alpha) / alpha);
    double w = uwoc_rng_normal(&r);
    for (int i = 0; i < lk->n; i++) {
        double var;
        double y = detect(p, lk->rx_bw, fade * lk->u[i], &var);
        if (clean)
            clean[i] = y;
        if (noisy) {
            w += alpha * (norm * uwoc_rng_normal(&r) - w);
            noisy[i] = y + sqrt(var) * w;
        }
    }
}

static inline double qfunc(double x)
{
    return 0.5 * erfc(x * M_SQRT1_2);
}

void uwoc_link_decide(const uwoc_link *lk, double fade, uwoc_decision *d)
{
    memset(d, 0, sizeof *d);
    const uwoc_link_params *p = &lk->p;
    const int nl = lk->levels, n = lk->n;
    double mu[4] = {0}, sd[4] = {0};
    int cnt[4] = {0};
    double pavg = 0.0;

    for (int i = 0; i < n; i++)
        pavg += lk->u[i];
    d->prx_w = fade * pavg / n;

    for (int k = 0; k < p->nsym; k++) {
        double var;
        double y = detect(p, lk->rx_bw, fade * lk->u[(k * p->sps + lk->delay) % n], &var);
        int s = lk->sym[k];
        mu[s] += y;
        sd[s] += sqrt(var);
        cnt[s]++;
    }
    for (int s = 0; s < nl; s++) {
        if (!cnt[s])
            continue;
        mu[s] /= cnt[s];
        sd[s] /= cnt[s];
        d->mu[s] = mu[s];
    }
    /* Thresholds weighted by the noise of the two neighbouring levels. */
    d->q = INFINITY;
    for (int s = 0; s + 1 < nl; s++) {
        double den = sd[s] + sd[s + 1];
        d->thr[s] = den > 0 ? (sd[s] * mu[s + 1] + sd[s + 1] * mu[s]) / den
                            : 0.5 * (mu[s] + mu[s + 1]);
        double q = den > 0 ? (mu[s + 1] - mu[s]) / den : INFINITY;
        if (q < d->q)
            d->q = q;
    }

    /* Each symbol is judged with its own level, so inter-symbol interference
     * is counted sample by sample, not as an average. */
    double pe = 0.0;
    for (int k = 0; k < p->nsym; k++) {
        double var;
        double y = detect(p, lk->rx_bw, fade * lk->u[(k * p->sps + lk->delay) % n], &var);
        double sg = sqrt(var);
        int s = lk->sym[k];
        if (s + 1 < nl)
            pe += qfunc((d->thr[s] - y) / sg);
        if (s > 0)
            pe += qfunc((y - d->thr[s - 1]) / sg);
    }
    int bits = nl == 4 ? 2 : 1;
    d->ber = pe / p->nsym / bits; /* Gray mapping: one bit per symbol error */
    if (d->ber > 0.5)
        d->ber = 0.5;

    double var_mid;
    double mid = 0.5 * (mu[0] + mu[nl - 1]);
    double pmid = mid / (p->gain * p->resp);
    var_mid = 2.0 * UWOC_Q * p->gain * p->gain * p->excess * (p->resp * pmid + p->idark) *
              lk->rx_bw;
    d->sigma_shot = sqrt(var_mid);
    d->sigma_thermal = sqrt(4.0 * UWOC_KB * p->temp_k * lk->rx_bw / p->rload);
    double swing = 0.5 * (mu[nl - 1] - mu[0]);
    double noise = var_mid + d->sigma_thermal * d->sigma_thermal;
    d->snr_db = (swing > 0 && noise > 0) ? 10.0 * log10(swing * swing / noise) : -INFINITY;
}
