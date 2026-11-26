/*
 * api.c - JSON API over the core.
 *
 *   /api/meta      water types and detectors
 *   /api/phase     the three phase functions, for comparison
 *   /api/simulate  Monte Carlo channel + waveform chain
 *
 * Parameters arrive in the query string, in SI units.
 */
#include "server.h"

#include "../core/uwoc.h"

#include <math.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------- string builder */

void sb_printf(sbuf *s, const char *fmt, ...)
{
    if (s->failed)
        return;
    for (;;) {
        va_list ap;
        va_start(ap, fmt);
        size_t room = s->cap - s->len;
        int n = vsnprintf(s->buf ? s->buf + s->len : NULL, room, fmt, ap);
        va_end(ap);
        if (n < 0) {
            s->failed = 1;
            return;
        }
        if ((size_t)n < room) {
            s->len += (size_t)n;
            return;
        }
        size_t cap = s->cap ? s->cap * 2 : 1 << 16;
        while (cap < s->len + (size_t)n + 1)
            cap *= 2;
        char *b = realloc(s->buf, cap);
        if (!b) {
            s->failed = 1;
            return;
        }
        s->buf = b;
        s->cap = cap;
    }
}

void sb_num(sbuf *s, double x)
{
    if (isfinite(x))
        sb_printf(s, "%.5g", x);
    else
        sb_printf(s, "null");
}

static void sb_array(sbuf *s, const char *name, const double *v, int n)
{
    sb_printf(s, "\"%s\":[", name);
    for (int i = 0; i < n; i++) {
        if (i)
            sb_printf(s, ",");
        sb_num(s, v[i]);
    }
    sb_printf(s, "]");
}

/* -------------------------------------------------------- query parsing */

static const char *qfind(const char *q, const char *key, size_t *vlen)
{
    size_t kl = strlen(key);
    while (*q) {
        const char *end = strchr(q, '&');
        size_t tl = end ? (size_t)(end - q) : strlen(q);
        if (tl > kl && !strncmp(q, key, kl) && q[kl] == '=') {
            *vlen = tl - kl - 1;
            return q + kl + 1;
        }
        if (!end)
            break;
        q = end + 1;
    }
    return NULL;
}

static double qnum(const char *q, const char *key, double def, double lo, double hi)
{
    size_t n;
    const char *v = qfind(q, key, &n);
    if (!v || n == 0 || n > 40)
        return def;
    char tmp[48];
    memcpy(tmp, v, n);
    tmp[n] = 0;
    char *end;
    double x = strtod(tmp, &end);
    if (end == tmp || !isfinite(x))
        return def;
    return x < lo ? lo : (x > hi ? hi : x);
}

static int qis(const char *q, const char *key, const char *value)
{
    size_t n;
    const char *v = qfind(q, key, &n);
    return v && n == strlen(value) && !strncmp(v, value, n);
}

/* ------------------------------------------------------------- MC cache */

#define SLOTS 4
static struct {
    int used;
    unsigned long stamp;
    char key[512];
    uwoc_mc_result mc;
    uwoc_channel ch;
} g_cache[SLOTS];
static unsigned long g_stamp;
static pthread_mutex_t g_lock = PTHREAD_MUTEX_INITIALIZER;

static void mc_key(const uwoc_mc_params *p, char *out, size_t n)
{
    snprintf(out, n, "%.9g|%.9g|%d|%.9g|%.9g|%.9g|%.9g|%.9g|%.9g|%d|%.9g|%.9g|%.9g|%.9g|%.9g|%.9g|%.9g|%.9g|%llu|%llu",
             p->a, p->b, p->phase.kind, p->phase.g, p->phase.alpha, p->phase.g1, p->phase.g2,
             p->phase.n, p->phase.mu, p->source, p->w0, p->div, p->led_half_angle, p->range,
             p->rx_radius, p->rx_fov, p->rx_offset, p->map_halfwidth,
             (unsigned long long)p->photons, (unsigned long long)p->seed);
}

/* Returns the cached slot for these parameters, running the Monte Carlo when
 * needed. Call with g_lock held. */
static int mc_get(const uwoc_mc_params *p, int *cached)
{
    char key[512];
    mc_key(p, key, sizeof key);
    for (int i = 0; i < SLOTS; i++)
        if (g_cache[i].used && !strcmp(g_cache[i].key, key)) {
            g_cache[i].stamp = ++g_stamp;
            *cached = 1;
            return i;
        }
    /* an empty slot, else the least recently used */
    int victim = 0;
    for (int i = 0; i < SLOTS; i++) {
        if (!g_cache[i].used) {
            victim = i;
            break;
        }
        if (g_cache[i].stamp < g_cache[victim].stamp)
            victim = i;
    }
    if (g_cache[victim].used) {
        uwoc_mc_free(&g_cache[victim].mc);
        g_cache[victim].used = 0;
    }
    if (uwoc_mc_run(p, &g_cache[victim].mc) != 0)
        return -1;
    uwoc_channel_compute(&g_cache[victim].mc, &g_cache[victim].ch);
    snprintf(g_cache[victim].key, sizeof g_cache[victim].key, "%s", key);
    g_cache[victim].used = 1;
    g_cache[victim].stamp = ++g_stamp;
    *cached = 0;
    return victim;
}

/* ------------------------------------------------------------ endpoints */

static void api_meta(sbuf *s)
{
    int n;
    const uwoc_water *w = uwoc_water_presets(&n);
    sb_printf(s, "{\"waters\":[");
    for (int i = 0; i < n; i++)
        sb_printf(s, "%s{\"id\":\"%s\",\"label\":\"%s\",\"a\":%g,\"b\":%g}", i ? "," : "", w[i].id,
                  w[i].label, w[i].a, w[i].b);
    const uwoc_detector *d = uwoc_detector_presets(&n);
    sb_printf(s, "],\"detectors\":[");
    for (int i = 0; i < n; i++)
        sb_printf(s,
                  "%s{\"id\":\"%s\",\"label\":\"%s\",\"resp\":%g,\"gain\":%g,\"excess\":%g,"
                  "\"idark\":%g,\"sat\":%g}",
                  i ? "," : "", d[i].id, d[i].label, d[i].resp, d[i].gain, d[i].excess,
                  d[i].idark, d[i].rx_sat_w);
    sb_printf(s, "]}");
}

static uwoc_phase_params phase_from_query(const char *q)
{
    int kind = qis(q, "phase", "hg") ? UWOC_PH_HG : qis(q, "phase", "tthg") ? UWOC_PH_TTHG
                                                                           : UWOC_PH_FF;
    uwoc_phase_params p = uwoc_phase_default(kind);
    p.g = qnum(q, "g", p.g, 0.0, 0.995);
    return p;
}

static void api_phase(sbuf *s, const char *q)
{
    enum { N = 140 };
    static const char *names[] = {"hg", "tthg", "ff"};
    double th[N], v[N];
    for (int i = 0; i < N; i++)
        th[i] = 0.1 * pow(1800.0, (double)i / (N - 1));
    sb_printf(s, "{");
    sb_array(s, "theta_deg", th, N);
    uwoc_phase *ph = malloc(sizeof *ph);
    for (int k = 0; k < 3 && ph; k++) {
        uwoc_phase_params p = phase_from_query(q);
        p.kind = k;
        uwoc_phase_init(ph, &p);
        for (int i = 0; i < N; i++)
            v[i] = uwoc_phase_pdf(&p, th[i] * UWOC_PI / 180.0);
        sb_printf(s, ",\"%s\":{\"g\":%.5g,\"bb\":%.5g,", names[k], ph->g_mean, ph->bb);
        sb_array(s, "p", v, N);
        sb_printf(s, "}");
    }
    free(ph);
    sb_printf(s, "}");
}

static void write_map(sbuf *s, const uwoc_mc_result *mc)
{
    const int n = UWOC_MAP_NZ * UWOC_MAP_NX;
    const double decades = 8.0;
    float max = 0;
    for (int i = 0; i < n; i++)
        if (mc->map[i] > max)
            max = mc->map[i];
    sb_printf(s, "\"map\":{\"nz\":%d,\"nx\":%d,\"halfwidth\":%.6g,\"decades\":%g,\"max\":%.5g,\"hex\":\"",
              UWOC_MAP_NZ, UWOC_MAP_NX, mc->p.map_halfwidth, decades, (double)max);
    char *hex = malloc((size_t)n * 2 + 1);
    if (hex) {
        static const char digits[] = "0123456789abcdef";
        for (int i = 0; i < n; i++) {
            int q = 0;
            if (max > 0 && mc->map[i] > 0) {
                double l = 1.0 + log10((double)mc->map[i] / max) / decades;
                q = l <= 0 ? 0 : (int)(l * 255.0 + 0.5);
                if (q < 1)
                    q = 1;
            }
            hex[2 * i] = digits[q >> 4];
            hex[2 * i + 1] = digits[q & 15];
        }
        hex[2 * n] = 0;
        sb_printf(s, "%s", hex);
        free(hex);
    }
    sb_printf(s, "\"}");
}

static void write_channel(sbuf *s, const uwoc_mc_result *mc, const uwoc_channel *ch, int lite)
{
    const uwoc_mc_params *p = &mc->p;
    double c = p->a + p->b;
    sb_printf(s, "\"water\":{\"a\":%.6g,\"b\":%.6g,\"c\":%.6g,\"albedo\":%.5g,\"optical_depth\":%.5g},",
              p->a, p->b, c, c > 0 ? p->b / c : 0.0, c * p->range);
    sb_printf(s, "\"phase\":{\"g\":%.5g,\"bb\":%.5g},", mc->ph.g_mean, mc->ph.bb);
    sb_printf(s, "\"channel\":{\"h0\":");
    sb_num(s, ch->h0);
    sb_printf(s, ",\"h0_err\":");
    sb_num(s, ch->h0_err);
    sb_printf(s, ",\"h0_ballistic\":");
    sb_num(s, ch->h0_ballistic);
    sb_printf(s, ",\"beer_lambert\":");
    sb_num(s, ch->beer_lambert);
    sb_printf(s, ",\"geom\":");
    sb_num(s, ch->geom);
    sb_printf(s, ",\"tau_rms\":");
    sb_num(s, ch->tau_rms_s);
    sb_printf(s, ",\"mean_excess\":");
    sb_num(s, ch->mean_excess_s);
    sb_printf(s, ",\"bw3db\":");
    sb_num(s, ch->bw3db_hz);
    sb_printf(s, ",\"v\":%.6g,", ch->v);
    sb_array(s, "orders", ch->order_w, UWOC_ORDERS);
    if (!lite) {
        sb_printf(s, ",");
        sb_array(s, "t", ch->h_t, UWOC_H_BINS + 1);
        sb_printf(s, ",");
        sb_array(s, "h", ch->h, UWOC_H_BINS);
        sb_printf(s, ",");
        sb_array(s, "f", ch->f, UWOC_F_BINS);
        sb_printf(s, ",");
        sb_array(s, "hf", ch->hf, UWOC_F_BINS);
    }
    sb_printf(s, "}");
    if (lite)
        return;

    /* irradiance on the receiver plane per unit transmitted power [1/m^2] */
    double e[UWOC_RAD_BINS];
    for (int i = 0; i < UWOC_RAD_BINS; i++) {
        double r0 = mc->rad_edges[i], r1 = mc->rad_edges[i + 1];
        e[i] = mc->rad_w[i] / (UWOC_PI * (r1 * r1 - r0 * r0));
    }
    sb_printf(s, ",\"plane\":{");
    sb_array(s, "r", mc->rad_edges, UWOC_RAD_BINS + 1);
    sb_printf(s, ",");
    sb_array(s, "e", e, UWOC_RAD_BINS);
    sb_printf(s, "},");
    write_map(s, mc);
    sb_printf(s, ",\"paths\":[");
    for (int i = 0; i < mc->npaths; i++) {
        sb_printf(s, "%s[", i ? "," : "");
        for (int j = 0; j < mc->path_len[i]; j++)
            sb_printf(s, "%s%.4g,%.4g,%.5g", j ? "," : "", (double)mc->path[i][j][0],
                      (double)mc->path[i][j][1], (double)mc->path[i][j][2]);
        sb_printf(s, "]");
    }
    sb_printf(s, "]");
}

static void write_link(sbuf *s, const char *q, const uwoc_mc_result *mc)
{
    uwoc_link_params lp = uwoc_link_default();
    lp.modulation = qis(q, "mod", "pam4") ? UWOC_MOD_PAM4 : UWOC_MOD_OOK;
    lp.pattern = qis(q, "pattern", "pulse") ? UWOC_PAT_PULSE : UWOC_PAT_RANDOM;
    lp.bitrate = qnum(q, "bitrate", lp.bitrate, 1e3, 1e11);
    lp.nsym = (int)qnum(q, "nsym", lp.nsym, 64, 4096);
    lp.ptx_w = qnum(q, "ptx", lp.ptx_w, 1e-9, 1e3);
    lp.mod_index = qnum(q, "m", lp.mod_index, 0.01, 1.0);
    lp.tx_sat_ratio = qnum(q, "txsat", 0.0, 0.0, 100.0);
    lp.tx_bw_hz = qnum(q, "txbw", 0.0, 0.0, 1e12);
    lp.rx_bw_hz = qnum(q, "rxbw", 0.0, 0.0, 1e12);
    lp.pbg_w = qnum(q, "pbg", 0.0, 0.0, 1.0);
    lp.seed = (uint64_t)qnum(q, "lseed", 7, 0, 1e9);
    const uwoc_detector *det = qis(q, "det", "pin")    ? uwoc_detector_find("pin")
                               : qis(q, "det", "sipm") ? uwoc_detector_find("sipm")
                                                       : uwoc_detector_find("apd");
    lp.resp = det->resp;
    lp.gain = det->gain;
    lp.excess = det->excess;
    lp.idark = det->idark;
    lp.rx_sat_w = qnum(q, "rxsat", 0, 0, 1) > 0.5 ? det->rx_sat_w : 0.0;

    uwoc_fading_params fp = uwoc_fading_default(
        qis(q, "fading", "ln")    ? UWOC_FD_LOGNORMAL
        : qis(q, "fading", "gg")  ? UWOC_FD_GAMMAGAMMA
        : qis(q, "fading", "egg") ? UWOC_FD_EGG
                                  : UWOC_FD_NONE);
    fp.si = qnum(q, "si", fp.si, 1e-4, 3.0);
    fp.gg_alpha = qnum(q, "gga", fp.gg_alpha, 0.3, 50.0);
    fp.gg_beta = qnum(q, "ggb", fp.gg_beta, 0.3, 50.0);
    fp.egg_w = qnum(q, "eggw", fp.egg_w, 0.0, 0.95);
    fp.rho = qnum(q, "rho", fp.rho, 0.0, 0.999);
    double fade = qnum(q, "fade", 1.0, 1e-6, 100.0);

    uwoc_link lk;
    if (uwoc_link_build(&lp, mc, &lk) != 0) {
        sb_printf(s, ",\"link\":null");
        return;
    }
    uwoc_decision d;
    uwoc_link_decide(&lk, fade, &d);

    int show = lk.n < 400 * lp.sps ? lk.n : 400 * lp.sps;
    double *clean = malloc((size_t)lk.n * sizeof *clean);
    double *noisy = malloc((size_t)lk.n * sizeof *noisy);
    if (!clean || !noisy) {
        free(clean);
        free(noisy);
        uwoc_link_free(&lk);
        sb_printf(s, ",\"link\":null");
        return;
    }
    uwoc_link_detect(&lk, fade, clean, noisy);

    sb_printf(s, ",\"link\":{\"dt\":%.6g,\"sps\":%d,\"levels\":%d,\"delay\":%d,\"ntaps\":%d,"
                 "\"taps_lost\":%.4g,\"rx_bw\":%.6g,\"fade\":%.6g,\"pulse\":%d,",
              lk.dt, lp.sps, lk.levels, lk.delay, lk.ntaps, lk.taps_lost, lk.rx_bw, fade,
              lp.pattern == UWOC_PAT_PULSE);
    sb_printf(s, "\"ber\":");
    sb_num(s, d.ber);
    sb_printf(s, ",\"q\":");
    sb_num(s, d.q);
    sb_printf(s, ",\"snr_db\":");
    sb_num(s, d.snr_db);
    sb_printf(s, ",\"prx\":");
    sb_num(s, d.prx_w);
    sb_printf(s, ",\"sigma_shot\":");
    sb_num(s, d.sigma_shot);
    sb_printf(s, ",\"sigma_thermal\":");
    sb_num(s, d.sigma_thermal);
    sb_printf(s, ",");
    sb_array(s, "mu", d.mu, lk.levels);
    sb_printf(s, ",");
    sb_array(s, "thr", d.thr, lk.levels - 1);
    sb_printf(s, ",");
    sb_array(s, "tx", lk.tx, show);
    sb_printf(s, ",");
    sb_array(s, "rx", clean, show);
    sb_printf(s, ",");
    sb_array(s, "rxn", noisy, show);
    sb_printf(s, "}");
    free(clean);
    free(noisy);

    /* fading: a correlated series, the error rate at each of its states */
    enum { NS = 400, NH = 20000, HB = 48 };
    double series[NS], ber[NS];
    uwoc_fading_series(&fp, 21, NS, series);
    double avg = 0, out = 0;
    for (int i = 0; i < NS; i++) {
        uwoc_decision di;
        uwoc_link_decide(&lk, series[i], &di);
        ber[i] = di.ber;
        avg += di.ber / NS;
        out += (di.ber > 3.8e-3) / (double)NS;
    }
    double mean, si;
    uwoc_fading_moments(&fp, &mean, &si);
    sb_printf(s, ",\"fading\":{\"kind\":%d,\"si\":%.5g,\"rho\":%.4g,\"ber_avg\":", fp.kind, si,
              fp.rho);
    sb_num(s, avg);
    sb_printf(s, ",\"outage\":%.4g,", out);
    sb_array(s, "series", series, NS);
    sb_printf(s, ",");
    sb_array(s, "ber", ber, NS);
    double *big = malloc(NH * sizeof *big);
    if (big) {
        uwoc_fading_params fi = fp;
        fi.rho = 0.0;
        uwoc_fading_series(&fi, 22, NH, big);
        double hist[HB] = {0};
        const double xmax = 3.0;
        for (int i = 0; i < NH; i++) {
            int k = (int)(big[i] / xmax * HB);
            if (k < HB)
                hist[k] += HB / (xmax * NH);
        }
        sb_printf(s, ",\"hist_max\":%g,", xmax);
        sb_array(s, "hist", hist, HB);
        free(big);
    }
    sb_printf(s, "}");
    uwoc_link_free(&lk);
}

static void api_simulate(sbuf *s, const char *q, int *status)
{
    uwoc_mc_params p = uwoc_mc_default();
    p.a = qnum(q, "a", p.a, 0.0, 10.0);
    p.b = qnum(q, "b", p.b, 0.0, 10.0);
    p.phase = phase_from_query(q);
    p.source = qis(q, "source", "led") ? UWOC_SRC_LED : UWOC_SRC_LASER;
    p.w0 = qnum(q, "w0", p.w0, 1e-5, 0.5);
    p.div = qnum(q, "div", p.div, 0.0, 0.5);
    p.led_half_angle = qnum(q, "led", p.led_half_angle, 0.01, 1.5);
    p.range = qnum(q, "range", p.range, 0.1, 500.0);
    p.rx_radius = qnum(q, "rxr", p.rx_radius, 1e-4, 5.0);
    p.rx_fov = qnum(q, "fov", p.rx_fov, 1e-3, UWOC_PI / 2);
    p.rx_offset = qnum(q, "offset", 0.0, -50.0, 50.0);
    p.map_halfwidth = qnum(q, "mapw", p.range / 6.0, 0.01, 200.0);
    p.photons = (uint64_t)qnum(q, "photons", 1e6, 1e3, 2e7);
    p.seed = (uint64_t)qnum(q, "seed", 1, 0, 1e9);
    int lite = qnum(q, "lite", 0, 0, 1) > 0.5;

    pthread_mutex_lock(&g_lock);
    int cached = 0;
    int slot = mc_get(&p, &cached);
    if (slot < 0) {
        pthread_mutex_unlock(&g_lock);
        *status = 400;
        sb_printf(s, "{\"error\":\"sin memoria para la simulacion\"}");
        return;
    }
    const uwoc_mc_result *mc = &g_cache[slot].mc;
    sb_printf(s, "{\"mc\":{\"photons\":%llu,\"detections\":%zu,\"events\":%llu,\"elapsed_ms\":%.1f,"
                 "\"cached\":%d,\"range\":%.6g,\"rx_radius\":%.6g,\"rx_offset\":%.6g,"
                 "\"rx_fov\":%.6g},",
              (unsigned long long)p.photons, mc->ndet, (unsigned long long)mc->events,
              mc->elapsed_s * 1e3, cached, p.range, p.rx_radius, p.rx_offset, p.rx_fov);
    write_channel(s, mc, &g_cache[slot].ch, lite);
    write_link(s, q, mc);
    sb_printf(s, "}");
    pthread_mutex_unlock(&g_lock);
}

char *api_handle(const char *path, const char *query, size_t *len, int *status)
{
    sbuf s = {0};
    *status = 200;
    if (!strcmp(path, "/api/meta"))
        api_meta(&s);
    else if (!strcmp(path, "/api/phase"))
        api_phase(&s, query);
    else if (!strcmp(path, "/api/simulate"))
        api_simulate(&s, query, status);
    else
        return NULL;
    if (s.failed || !s.buf) {
        free(s.buf);
        return NULL;
    }
    *len = s.len;
    return s.buf;
}
