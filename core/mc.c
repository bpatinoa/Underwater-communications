/*
 * mc.c - Monte Carlo photon transport between a source and a receiver plane.
 *
 * Geometry: the source sits at the origin and points along +z; the receiver
 * plane is z = range. Free paths are drawn from the scattering coefficient b
 * alone and absorption is applied analytically as exp(-a L) along the path
 * length L, which has lower variance than killing photons at absorption
 * events and gives the arrival time of every photon as L / v.
 *
 * References
 *   Gabriel et al., J. Opt. Commun. Netw. 5 (2013)
 *   Cochenour, Mullen & Laux, IEEE J. Ocean. Eng. 33 (2008)
 *   Tang, Dong & Zhang, IEEE Trans. Commun. 62 (2014)
 */
#include "uwoc.h"

#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#define RAD_RMIN 1e-3  /* first radial edge after zero [m] */
#define RAD_RMAX 100.0 /* last radial edge [m] */
#define KILL_LOG 16.0  /* drop photons that cannot arrive above exp(-16) */
#define MAX_EVENTS 100000

uwoc_mc_params uwoc_mc_default(void)
{
    uwoc_mc_params p;
    memset(&p, 0, sizeof p);
    p.a = 0.179;
    p.b = 0.219;
    p.phase = uwoc_phase_default(UWOC_PH_FF);
    p.source = UWOC_SRC_LASER;
    p.w0 = 1e-3;
    p.div = 1.5e-3;
    p.led_half_angle = 15.0 * UWOC_PI / 180.0;
    p.range = 10.0;
    p.rx_radius = 0.025;
    p.rx_fov = 90.0 * UWOC_PI / 180.0;
    p.rx_offset = 0.0;
    p.n_water = 1.33;
    p.map_halfwidth = 10.0 / 6.0;
    p.photons = 1000000;
    p.seed = 1;
    p.threads = 0;
    return p;
}

static double led_order(double half_angle)
{
    double c = cos(half_angle);
    if (c <= 0.0)
        return 0.0;
    if (c >= 1.0 - 1e-12)
        return 1e6;
    return -log(2.0) / log(c);
}

double uwoc_geom_fraction(const uwoc_mc_params *p)
{
    double d = p->range, ra = p->rx_radius, off = fabs(p->rx_offset);
    if (p->source == UWOC_SRC_LED && off == 0.0 && p->w0 < 0.05 * ra) {
        /* point source with radiant intensity ~ cos^m */
        double m = led_order(p->led_half_angle);
        return 1.0 - pow(d / hypot(d, ra), m + 1.0);
    }
    if (p->source == UWOC_SRC_LASER && off == 0.0) {
        /* Gaussian spot of 1/e^2 radius wd on the plane */
        double wd2 = p->w0 * p->w0 + d * d * p->div * p->div;
        return 1.0 - exp(-2.0 * ra * ra / wd2);
    }
    /* General case: integrate the plane irradiance over the offset disc.
     * The source profile is convolved with the angular pattern numerically. */
    const int NR = 96, NP = 96;
    double m = led_order(p->led_half_angle);
    double wd2 = p->w0 * p->w0 + d * d * p->div * p->div;
    double sum = 0.0;
    for (int i = 0; i < NR; i++) {
        double rr = ra * sqrt((i + 0.5) / NR); /* equal-area rings */
        for (int j = 0; j < NP; j++) {
            double phi = 2.0 * UWOC_PI * (j + 0.5) / NP;
            double x = off + rr * cos(phi), y = rr * sin(phi);
            double r2 = x * x + y * y, e;
            if (p->source == UWOC_SRC_LASER) {
                e = 2.0 / (UWOC_PI * wd2) * exp(-2.0 * r2 / wd2);
            } else {
                double c = d / sqrt(d * d + r2);
                e = (m + 1.0) / (2.0 * UWOC_PI) * pow(c, m + 3.0) / (d * d);
            }
            sum += e;
        }
    }
    return sum / (NR * NP) * UWOC_PI * ra * ra;
}

typedef struct {
    const uwoc_mc_params *p;
    const uwoc_phase *ph;
    uint64_t photons, seed;
    uint64_t map_quota;
    int path_quota;
    /* outputs */
    size_t ndet, cap;
    float *excess;
    uint8_t *order;
    double rad_w[UWOC_RAD_BINS];
    float *map;
    uint64_t map_done;
    int npaths;
    int path_len[UWOC_NPATHS];
    float (*path)[UWOC_PATH_MAXV][3];
    uint64_t events;
    int failed;
} worker;

static inline int rad_bin(double r)
{
    if (r < RAD_RMIN)
        return 0;
    static const double inv = (UWOC_RAD_BINS - 1) / 11.512925464970229; /* ln(RMAX/RMIN) */
    int k = 1 + (int)(log(r / RAD_RMIN) * inv);
    return k < UWOC_RAD_BINS ? k : -1;
}

/* Track-length estimator of the fluence, projected on the x-z plane. */
static void deposit(worker *w, double x, double z, double ux, double uz, double len,
                    double L, uwoc_rng *rng)
{
    const uwoc_mc_params *p = w->p;
    double cell = p->range / UWOC_MAP_NZ;
    double proj = len * hypot(ux, uz);
    int k = (int)(proj / cell) + 1;
    if (k > 4 * UWOC_MAP_NZ)
        k = 4 * UWOC_MAP_NZ;
    double step = len / k;
    double jit = uwoc_rng_u(rng);
    double sx = (double)UWOC_MAP_NX / (2.0 * p->map_halfwidth);
    double sz = (double)UWOC_MAP_NZ / p->range;
    for (int i = 0; i < k; i++) {
        double t = (i + jit) * step;
        double px = (x + t * ux + p->map_halfwidth) * sx;
        double pz = (z + t * uz) * sz;
        if (px < 0.0 || pz < 0.0)
            continue;
        int ix = (int)px, iz = (int)pz;
        if (ix >= UWOC_MAP_NX || iz >= UWOC_MAP_NZ)
            continue;
        w->map[iz * UWOC_MAP_NX + ix] += (float)(step * exp(-p->a * (L + t)));
    }
}

static int push_detection(worker *w, double excess, int order)
{
    if (w->ndet == w->cap) {
        size_t cap = w->cap ? w->cap * 2 : 4096;
        float *e = realloc(w->excess, cap * sizeof *e);
        if (!e)
            return -1;
        w->excess = e;
        uint8_t *o = realloc(w->order, cap * sizeof *o);
        if (!o)
            return -1;
        w->order = o;
        w->cap = cap;
    }
    w->excess[w->ndet] = (float)excess;
    w->order[w->ndet] = (uint8_t)(order > 255 ? 255 : order);
    w->ndet++;
    return 0;
}

static void *run_worker(void *arg)
{
    worker *w = arg;
    const uwoc_mc_params *p = w->p;
    uwoc_rng rng;
    uwoc_rng_seed(&rng, w->seed);

    const double d = p->range, a = p->a, b = p->b;
    const double a_kill = a > 0.01 ? a : 0.01;
    const double cos_fov = cos(p->rx_fov);
    const double ra2 = p->rx_radius * p->rx_radius;
    const double led_m = led_order(p->led_half_angle);

    for (uint64_t n = 0; n < w->photons; n++) {
        int do_map = w->map_done < w->map_quota;
        int do_path = w->npaths < w->path_quota;
        int nv = 0;
        float (*pv)[3] = do_path ? w->path[w->npaths] : NULL;

        /* launch */
        double r0 = p->w0 * sqrt(-0.5 * log(uwoc_rng_u1(&rng)));
        double f0 = 2.0 * UWOC_PI * uwoc_rng_u(&rng);
        double x = r0 * cos(f0), y = r0 * sin(f0), z = 0.0;
        double ct, st;
        if (p->source == UWOC_SRC_LED) {
            ct = pow(uwoc_rng_u1(&rng), 1.0 / (led_m + 1.0));
            st = sqrt(1.0 - ct * ct);
        } else {
            double th = p->div * sqrt(-0.5 * log(uwoc_rng_u1(&rng)));
            ct = cos(th);
            st = sin(th);
        }
        double f1 = 2.0 * UWOC_PI * uwoc_rng_u(&rng);
        double ux = st * cos(f1), uy = st * sin(f1), uz = ct;
        double L = 0.0;
        int order = 0;

        if (do_path) {
            pv[0][0] = (float)x, pv[0][1] = (float)z, pv[0][2] = 0.0f;
            nv = 1;
        }

        for (;;) {
            double ell = b > 0.0 ? -log(uwoc_rng_u1(&rng)) / b : INFINITY;
            if (uz > 0.0) {
                double tp = (d - z) / uz;
                if (tp <= ell) {
                    /* reaches the receiver plane */
                    if (do_map)
                        deposit(w, x, z, ux, uz, tp, L, &rng);
                    double xh = x + tp * ux, yh = y + tp * uy, Lh = L + tp;
                    double wgt = exp(-a * Lh);
                    int k = rad_bin(hypot(xh, yh));
                    if (k >= 0)
                        w->rad_w[k] += wgt;
                    double dx = xh - p->rx_offset;
                    if (dx * dx + yh * yh <= ra2 && uz >= cos_fov) {
                        if (push_detection(w, Lh - d, order) != 0) {
                            w->failed = 1;
                            return NULL;
                        }
                    }
                    if (do_path && nv < UWOC_PATH_MAXV) {
                        pv[nv][0] = (float)xh, pv[nv][1] = (float)d, pv[nv][2] = (float)Lh;
                        nv++;
                    }
                    break;
                }
            }
            if (!isfinite(ell))
                break; /* no scattering and heading away */
            if (do_map)
                deposit(w, x, z, ux, uz, ell, L, &rng);
            x += ell * ux, y += ell * uy, z += ell * uz;
            L += ell;
            if (do_path && nv < UWOC_PATH_MAXV) {
                pv[nv][0] = (float)x, pv[nv][1] = (float)z, pv[nv][2] = (float)L;
                nv++;
            }
            /* The shortest way left to the plane is straight: excess >= L - z. */
            if (a_kill * (L - z) > KILL_LOG || ++order > MAX_EVENTS)
                break;
            w->events++;

            /* scatter */
            uwoc_phase_sample(w->ph, &rng, &ct, &st);
            double phi = 2.0 * UWOC_PI * uwoc_rng_u(&rng);
            double cp = cos(phi), sp = sin(phi);
            double t = hypot(ux, uy);
            double nx, ny, nz;
            if (t < 1e-14) {
                nx = st * cp, ny = st * sp, nz = uz > 0.0 ? ct : -ct;
            } else {
                nx = st * (ux * uz * cp - uy * sp) / t + ux * ct;
                ny = st * (uy * uz * cp + ux * sp) / t + uy * ct;
                nz = -st * cp * t + uz * ct;
            }
            double inv = 1.0 / sqrt(nx * nx + ny * ny + nz * nz);
            ux = nx * inv, uy = ny * inv, uz = nz * inv;
        }

        if (do_map)
            w->map_done++;
        if (do_path) {
            w->path_len[w->npaths] = nv;
            w->npaths++;
        }
    }
    return NULL;
}

int uwoc_mc_run(const uwoc_mc_params *p, uwoc_mc_result *out)
{
    memset(out, 0, sizeof *out);
    out->p = *p;
    uwoc_phase_init(&out->ph, &p->phase);

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    int nt = p->threads;
    if (nt <= 0) {
        long n = sysconf(_SC_NPROCESSORS_ONLN);
        nt = n > 0 ? (int)n : 1;
    }
    if (nt > 64)
        nt = 64;
    if ((uint64_t)nt > p->photons)
        nt = p->photons ? (int)p->photons : 1;

    out->rad_edges[0] = 0.0;
    for (int i = 1; i <= UWOC_RAD_BINS; i++)
        out->rad_edges[i] =
            RAD_RMIN * pow(RAD_RMAX / RAD_RMIN, (double)(i - 1) / (UWOC_RAD_BINS - 1));

    /* The side view needs far fewer photons than the impulse response. */
    uint64_t map_total = p->photons < 200000 ? p->photons : 200000;

    worker *ws = calloc((size_t)nt, sizeof *ws);
    pthread_t *th = calloc((size_t)nt, sizeof *th);
    out->map = calloc((size_t)UWOC_MAP_NZ * UWOC_MAP_NX, sizeof(float));
    out->path = calloc(UWOC_NPATHS, sizeof *out->path);
    int rc = -1;
    if (!ws || !th || !out->map || !out->path)
        goto done;

    int started = 0;
    for (int i = 0; i < nt; i++) {
        worker *w = &ws[i];
        w->p = p;
        w->ph = &out->ph;
        w->photons = p->photons / nt + ((uint64_t)i < p->photons % nt ? 1 : 0);
        w->seed = p->seed * 0x9e3779b97f4a7c15ULL + (uint64_t)i * 0xd1b54a32d192ed03ULL + 1;
        w->map_quota = map_total / nt + ((uint64_t)i < map_total % nt ? 1 : 0);
        w->map = calloc((size_t)UWOC_MAP_NZ * UWOC_MAP_NX, sizeof(float));
        if (i == 0) {
            w->path_quota = UWOC_NPATHS;
            w->path = out->path;
        }
        if (!w->map || pthread_create(&th[i], NULL, run_worker, w) != 0) {
            w->failed = 1;
            break;
        }
        started++;
    }
    int failed = started < nt;
    for (int i = 0; i < started; i++)
        pthread_join(th[i], NULL);

    size_t total = 0;
    for (int i = 0; i < nt; i++) {
        failed |= ws[i].failed;
        total += ws[i].ndet;
    }
    if (!failed) {
        out->excess = malloc((total ? total : 1) * sizeof(float));
        out->order = malloc(total ? total : 1);
        failed = !out->excess || !out->order;
    }
    if (!failed) {
        size_t at = 0;
        const double inv_n = 1.0 / (double)p->photons;
        for (int i = 0; i < nt; i++) {
            worker *w = &ws[i];
            if (w->ndet) {
                memcpy(out->excess + at, w->excess, w->ndet * sizeof(float));
                memcpy(out->order + at, w->order, w->ndet);
                at += w->ndet;
            }
            for (int k = 0; k < UWOC_RAD_BINS; k++)
                out->rad_w[k] += w->rad_w[k] * inv_n;
            for (int k = 0; k < UWOC_MAP_NZ * UWOC_MAP_NX; k++)
                out->map[k] += w->map[k];
            out->map_photons += w->map_done;
            out->events += w->events;
        }
        out->ndet = total;
        out->npaths = ws[0].npaths;
        memcpy(out->path_len, ws[0].path_len, sizeof out->path_len);
        /* track length per cell area and per photon: [1/m] per unit power */
        double cell = (p->range / UWOC_MAP_NZ) * (2.0 * p->map_halfwidth / UWOC_MAP_NX);
        float s = (float)(1.0 / (cell * (double)(out->map_photons ? out->map_photons : 1)));
        for (int k = 0; k < UWOC_MAP_NZ * UWOC_MAP_NX; k++)
            out->map[k] *= s;
        rc = 0;
    }

done:
    if (ws)
        for (int i = 0; i < nt; i++) {
            free(ws[i].excess);
            free(ws[i].order);
            free(ws[i].map);
        }
    free(ws);
    free(th);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    out->elapsed_s = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
    if (rc != 0)
        uwoc_mc_free(out);
    return rc;
}

void uwoc_mc_free(uwoc_mc_result *r)
{
    free(r->excess);
    free(r->order);
    free(r->map);
    free(r->path);
    r->excess = NULL;
    r->order = NULL;
    r->map = NULL;
    r->path = NULL;
    r->ndet = 0;
}
