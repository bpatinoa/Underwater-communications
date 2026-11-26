/*
 * channel.c - Channel descriptors from the Monte Carlo detections, and
 *             turbulence / bubble fading.
 *
 * References
 *   Tang, Dong & Zhang, IEEE Trans. Commun. 62 (2014)  - h(t), H0, tau_RMS
 *   Jamali et al., IEEE Trans. Commun. 66 (2018)       - fading statistics
 *   Zedini et al., IEEE Trans. Commun. 67 (2019)       - EGG density
 */
#include "uwoc.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* -------------------------------------------------- Channel descriptors */

void uwoc_channel_compute(const uwoc_mc_result *mc, uwoc_channel *ch)
{
    memset(ch, 0, sizeof *ch);
    const uwoc_mc_params *p = &mc->p;
    const double v = UWOC_C0 / p->n_water;
    const double n = (double)p->photons;
    ch->v = v;

    const double lr = log(UWOC_H_TMAX / UWOC_H_TMIN) / UWOC_H_BINS;
    for (int i = 0; i <= UWOC_H_BINS; i++)
        ch->h_t[i] = UWOC_H_TMIN * exp(lr * i);

    double sw = 0, sw2 = 0, sb = 0, st = 0, stt = 0;
    double bins[UWOC_H_BINS] = {0};
    const double base = exp(-p->a * p->range);
    for (size_t i = 0; i < mc->ndet; i++) {
        double e = mc->excess[i];
        double w = base * exp(-p->a * e);
        double t = e / v;
        sw += w;
        sw2 += w * w;
        st += w * t;
        stt += w * t * t;
        int o = mc->order[i];
        ch->order_w[o < UWOC_ORDERS ? o : UWOC_ORDERS - 1] += w;
        if (o == 0) {
            sb += w;
            continue;
        }
        int k = t > UWOC_H_TMIN ? (int)(log(t / UWOC_H_TMIN) / lr) : 0;
        if (k < UWOC_H_BINS)
            bins[k] += w;
    }
    ch->h0 = sw / n;
    ch->h0_err = sqrt(sw2) / n;
    ch->h0_ballistic = sb / n;
    if (sw > 0) {
        double m = st / sw;
        double var = stt / sw - m * m;
        ch->mean_excess_s = m;
        ch->tau_rms_s = var > 0 ? sqrt(var) : 0.0;
        for (int i = 0; i < UWOC_ORDERS; i++)
            ch->order_w[i] /= sw;
    }
    for (int i = 0; i < UWOC_H_BINS; i++)
        ch->h[i] = bins[i] / n / (ch->h_t[i + 1] - ch->h_t[i]);

    ch->geom = uwoc_geom_fraction(p);
    ch->beer_lambert = exp(-(p->a + p->b) * p->range) * ch->geom;

    /* |H(f)| from the binned response; the ballistic part sits at t = 0. */
    int found = 0;
    for (int j = 0; j < UWOC_F_BINS; j++) {
        double f = 1e6 * pow(10.0, j / 10.0);
        double re = sb, im = 0.0;
        for (int i = 0; i < UWOC_H_BINS; i++) {
            if (bins[i] == 0.0)
                continue;
            double tc = sqrt(ch->h_t[i] * ch->h_t[i + 1]);
            re += bins[i] * cos(2.0 * UWOC_PI * f * tc);
            im -= bins[i] * sin(2.0 * UWOC_PI * f * tc);
        }
        ch->f[j] = f;
        ch->hf[j] = sw > 0 ? hypot(re, im) / sw : 0.0;
        if (!found && j > 0 && ch->hf[j] < M_SQRT1_2) {
            double y0 = ch->hf[j - 1], y1 = ch->hf[j];
            double w = (y0 - M_SQRT1_2) / (y0 - y1);
            ch->bw3db_hz = ch->f[j - 1] * pow(f / ch->f[j - 1], w);
            found = 1;
        }
    }
}

int uwoc_channel_fir(const uwoc_mc_result *mc, double dt, double *taps, int maxtaps,
                     double *lost)
{
    const uwoc_mc_params *p = &mc->p;
    const double v = UWOC_C0 / p->n_water;
    const double n = (double)p->photons;
    const double base = exp(-p->a * p->range) / n;
    const double scale = 1.0 / (v * dt);
    double out = 0.0, all = 0.0;
    memset(taps, 0, (size_t)maxtaps * sizeof *taps);
    int last = 0;
    for (size_t i = 0; i < mc->ndet; i++) {
        double e = mc->excess[i];
        double w = base * exp(-p->a * e);
        all += w;
        double kf = e * scale + 0.5;
        if (kf >= (double)maxtaps) {
            out += w;
            continue;
        }
        int k = (int)kf;
        taps[k] += w;
        if (k > last)
            last = k;
    }
    if (lost)
        *lost = all > 0 ? out / all : 0.0;
    return last + 1;
}

/* --------------------------------------------------------------- Fading */

uwoc_fading_params uwoc_fading_default(int kind)
{
    uwoc_fading_params p;
    memset(&p, 0, sizeof p);
    p.kind = kind;
    p.si = 0.1;
    p.gg_alpha = 4.0;
    p.gg_beta = 2.0;
    /* Zedini et al. 2019, air bubbles at 2.4 L/min in fresh water. */
    p.egg_w = 0.2130;
    p.egg_lambda = 0.3291;
    p.egg_a = 1.4299;
    p.egg_b = 1.1817;
    p.egg_c = 17.1984;
    p.rho = 0.9;
    return p;
}

static double gamma_pdf(double k, double x)
{ /* shape k, mean 1 */
    if (x <= 0)
        return 0;
    return exp(k * log(k) + (k - 1.0) * log(x) - k * x - lgamma(k));
}

static double egg_pdf(const uwoc_fading_params *p, double x)
{
    if (x <= 0)
        return 0;
    double e = p->egg_w / p->egg_lambda * exp(-x / p->egg_lambda);
    double r = x / p->egg_b;
    double g = p->egg_c / p->egg_b *
               exp((p->egg_a * p->egg_c - 1.0) * log(r) - pow(r, p->egg_c) - lgamma(p->egg_a));
    return e + (1.0 - p->egg_w) * g;
}

double uwoc_fading_pdf(const uwoc_fading_params *p, double x)
{
    switch (p->kind) {
    case UWOC_FD_LOGNORMAL: {
        if (x <= 0)
            return 0;
        double s2 = log(1.0 + p->si), s = sqrt(s2);
        double z = (log(x) + 0.5 * s2) / s;
        return exp(-0.5 * z * z) / (x * s * sqrt(2.0 * UWOC_PI));
    }
    case UWOC_FD_EGG:
        return egg_pdf(p, x);
    default:
        return 0;
    }
}

void uwoc_fading_moments(const uwoc_fading_params *p, double *mean, double *si)
{
    double m = 1.0, s = 0.0;
    switch (p->kind) {
    case UWOC_FD_LOGNORMAL:
        s = p->si;
        break;
    case UWOC_FD_GAMMAGAMMA:
        s = 1.0 / p->gg_alpha + 1.0 / p->gg_beta + 1.0 / (p->gg_alpha * p->gg_beta);
        break;
    case UWOC_FD_EGG: {
        double w = p->egg_w, l = p->egg_lambda, a = p->egg_a, b = p->egg_b, c = p->egg_c;
        double m1 = w * l + (1 - w) * b * exp(lgamma(a + 1.0 / c) - lgamma(a));
        double m2 = 2 * w * l * l + (1 - w) * b * b * exp(lgamma(a + 2.0 / c) - lgamma(a));
        m = m1;
        s = m2 / (m1 * m1) - 1.0;
        break;
    }
    default:
        break;
    }
    if (mean)
        *mean = m;
    if (si)
        *si = s;
}

/* Inverse CDF of a density on (0, inf), tabulated on a log grid. */
#define ICDF_N 1024
typedef struct {
    double x[ICDF_N], c[ICDF_N], slope0;
} icdf;

typedef double (*pdf_fn)(const void *ctx, double x);

static void icdf_build(icdf *t, pdf_fn f, const void *ctx, double lo, double hi)
{
    double lr = log(hi / lo) / (ICDF_N - 1);
    double f0 = f(ctx, lo), f1 = f(ctx, lo * exp(lr));
    double s = (f0 > 0 && f1 > 0) ? log(f1 / f0) / lr : 0.0;
    if (!(s > -0.95))
        s = -0.95;
    t->slope0 = s;
    double acc = f0 * lo / (1.0 + s);
    double prev = f0;
    t->x[0] = lo;
    t->c[0] = acc;
    for (int i = 1; i < ICDF_N; i++) {
        double x0 = t->x[i - 1], x1 = lo * exp(lr * i);
        double fm = f(ctx, 0.5 * (x0 + x1)), fx = f(ctx, x1);
        acc += (x1 - x0) * (prev + 4.0 * fm + fx) / 6.0;
        t->x[i] = x1;
        t->c[i] = acc;
        prev = fx;
    }
    for (int i = 0; i < ICDF_N; i++)
        t->c[i] /= acc;
}

static double icdf_eval(const icdf *t, double u)
{
    if (u <= t->c[0])
        return t->x[0] * pow(u / t->c[0], 1.0 / (1.0 + t->slope0));
    int lo = 0, hi = ICDF_N - 1;
    if (u >= t->c[hi])
        return t->x[hi];
    while (hi - lo > 1) {
        int mid = (lo + hi) >> 1;
        if (t->c[mid] < u)
            lo = mid;
        else
            hi = mid;
    }
    double c0 = t->c[lo], c1 = t->c[hi];
    double w = c1 > c0 ? (u - c0) / (c1 - c0) : 0.5;
    return t->x[lo] + w * (t->x[hi] - t->x[lo]);
}

static double pdf_gamma_cb(const void *ctx, double x)
{
    return gamma_pdf(*(const double *)ctx, x);
}

static double pdf_egg_cb(const void *ctx, double x)
{
    return egg_pdf(ctx, x);
}

static inline double phi_cdf(double z)
{
    return 0.5 * erfc(-z * M_SQRT1_2);
}

void uwoc_fading_series(const uwoc_fading_params *p, uint64_t seed, int n, double *out)
{
    if (p->kind == UWOC_FD_NONE) {
        for (int i = 0; i < n; i++)
            out[i] = 1.0;
        return;
    }
    uwoc_rng r;
    uwoc_rng_seed(&r, seed ^ 0xfad1fad1fad1ULL);
    double rho = p->rho < 0 ? 0 : (p->rho > 0.9999 ? 0.9999 : p->rho);
    double inn = sqrt(1.0 - rho * rho);
    /* Gaussian copula: a correlated normal series mapped to the marginal. */
    double z1 = uwoc_rng_normal(&r), z2 = uwoc_rng_normal(&r);

    icdf *ta = NULL, *tb = NULL;
    double mean = 1.0;
    if (p->kind == UWOC_FD_GAMMAGAMMA) {
        ta = malloc(sizeof *ta);
        tb = malloc(sizeof *tb);
        if (ta && tb) {
            icdf_build(ta, pdf_gamma_cb, &p->gg_alpha, 1e-9, 60.0);
            icdf_build(tb, pdf_gamma_cb, &p->gg_beta, 1e-9, 60.0);
        }
    } else if (p->kind == UWOC_FD_EGG) {
        ta = malloc(sizeof *ta);
        if (ta)
            icdf_build(ta, pdf_egg_cb, p, 1e-7, 60.0);
        uwoc_fading_moments(p, &mean, NULL);
    }
    double s2 = log(1.0 + p->si), s = sqrt(s2);

    for (int i = 0; i < n; i++) {
        double v = 1.0;
        switch (p->kind) {
        case UWOC_FD_LOGNORMAL:
            v = exp(s * z1 - 0.5 * s2);
            break;
        case UWOC_FD_GAMMAGAMMA:
            if (ta && tb)
                v = icdf_eval(ta, phi_cdf(z1)) * icdf_eval(tb, phi_cdf(z2));
            break;
        case UWOC_FD_EGG:
            if (ta)
                v = icdf_eval(ta, phi_cdf(z1)) / mean;
            break;
        default:
            break;
        }
        out[i] = v;
        z1 = rho * z1 + inn * uwoc_rng_normal(&r);
        z2 = rho * z2 + inn * uwoc_rng_normal(&r);
    }
    free(ta);
    free(tb);
}
