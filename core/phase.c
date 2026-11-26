/*
 * phase.c - RNG, water presets and scattering phase functions.
 *
 * References
 *   Henyey & Greenstein, Astrophys. J. 93 (1941)
 *   Fournier & Forand, Proc. SPIE 2258 (1994)
 *   Mobley, Sundman & Boss, Appl. Opt. 41 (2002)   - FF form and Petzold fit
 *   Gabriel et al., J. Opt. Commun. Netw. 5 (2013) - TTHG in UWOC Monte Carlo
 */
#include "uwoc.h"

#include <math.h>
#include <string.h>

/* ------------------------------------------------------------------ RNG */

static uint64_t splitmix64(uint64_t *x)
{
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

void uwoc_rng_seed(uwoc_rng *r, uint64_t seed)
{
    for (int i = 0; i < 4; i++)
        r->s[i] = splitmix64(&seed);
}

double uwoc_rng_normal(uwoc_rng *r)
{
    /* Box-Muller; one value per call keeps the generator stateless. */
    double u = uwoc_rng_u1(r), v = uwoc_rng_u(r);
    return sqrt(-2.0 * log(u)) * cos(2.0 * UWOC_PI * v);
}

/* ---------------------------------------------------------------- Water */

/* Absorption and scattering coefficients in the blue-green window, as used
 * across the UWOC literature (Petzold's measurements via Mobley 1994). */
static const uwoc_water WATERS[] = {
    {"pure", "Mar puro", 0.053, 0.003},
    {"clear", "Océano claro", 0.114, 0.037},
    {"coastal", "Costera", 0.179, 0.219},
    {"harbor", "Puerto (turbia)", 0.295, 1.875},
};

const uwoc_water *uwoc_water_presets(int *count)
{
    if (count)
        *count = (int)(sizeof WATERS / sizeof WATERS[0]);
    return WATERS;
}

const uwoc_water *uwoc_water_find(const char *id)
{
    for (size_t i = 0; i < sizeof WATERS / sizeof WATERS[0]; i++)
        if (strcmp(WATERS[i].id, id) == 0)
            return &WATERS[i];
    return NULL;
}

/* ------------------------------------------------------ Phase functions */

uwoc_phase_params uwoc_phase_default(int kind)
{
    uwoc_phase_params p;
    memset(&p, 0, sizeof p);
    p.kind = kind;
    p.g = 0.930;
    /* Least-squares fit of the two-term form to the FF function below. */
    p.alpha = 0.993;
    p.g1 = 0.938;
    p.g2 = 0.311;
    /* FF fit to Petzold's average particle (Mobley et al. 2002). */
    p.n = 1.10;
    p.mu = 3.5835;
    return p;
}

static double hg(double g, double ct)
{
    double d = 1.0 + g * g - 2.0 * g * ct;
    return (1.0 - g * g) / (4.0 * UWOC_PI * d * sqrt(d));
}

static double ff(double n, double mu, double theta)
{
    if (theta < 1e-9)
        theta = 1e-9;
    double nu = 0.5 * (3.0 - mu);
    double k = 4.0 / (3.0 * (n - 1.0) * (n - 1.0));
    double s2 = sin(0.5 * theta);
    s2 *= s2;
    double d = k * s2;
    /* delta = 1 is a removable singularity; step off it. */
    if (fabs(1.0 - d) < 1e-5)
        d = (d < 1.0) ? 1.0 - 1e-5 : 1.0 + 1e-5;
    double dv = pow(d, nu);
    double d180 = k;
    double d180v = pow(d180, nu);
    double ct = cos(theta);
    double t1 = (nu * (1.0 - d) - (1.0 - dv) + (d * (1.0 - dv) - nu * (1.0 - d)) / s2) /
                (4.0 * UWOC_PI * (1.0 - d) * (1.0 - d) * dv);
    double t2 = (1.0 - d180v) / (16.0 * UWOC_PI * (d180 - 1.0) * d180v) * (3.0 * ct * ct - 1.0);
    return t1 + t2;
}

double uwoc_phase_pdf(const uwoc_phase_params *p, double theta)
{
    switch (p->kind) {
    case UWOC_PH_TTHG: {
        double ct = cos(theta);
        return p->alpha * hg(p->g1, ct) + (1.0 - p->alpha) * hg(-p->g2, ct);
    }
    case UWOC_PH_FF:
        return ff(p->n, p->mu, theta);
    default:
        return hg(p->g, cos(theta));
    }
}

#define THETA_MIN 1e-6

void uwoc_phase_init(uwoc_phase *ph, const uwoc_phase_params *p)
{
    ph->p = *p;
    const int n = UWOC_PH_TAB;
    double lr = log(UWOC_PI / THETA_MIN) / (n - 1);
    double f[UWOC_PH_TAB];
    for (int i = 0; i < n; i++) {
        double th = (i == n - 1) ? UWOC_PI : THETA_MIN * exp(lr * i);
        ph->theta[i] = th;
        f[i] = 2.0 * UWOC_PI * uwoc_phase_pdf(p, th) * sin(th);
    }
    /* Below the grid the integrand is a power law: f ~ theta^s. */
    double s = log(f[1] / f[0]) / lr;
    if (!(s > -0.95))
        s = -0.95;
    ph->slope0 = s;
    double acc = f[0] * ph->theta[0] / (1.0 + s);
    double m1 = acc; /* cos ~ 1 there */
    double back = 0.0;
    ph->cdf[0] = acc;
    for (int i = 1; i < n; i++) {
        double t0 = ph->theta[i - 1], t1 = ph->theta[i];
        /* Simpson on each cell: the forward peak is steep even on a log grid. */
        double tm = 0.5 * (t0 + t1);
        double fm = 2.0 * UWOC_PI * uwoc_phase_pdf(p, tm) * sin(tm);
        double h = t1 - t0;
        acc += h * (f[i - 1] + 4.0 * fm + f[i]) / 6.0;
        m1 += h * (f[i - 1] * cos(t0) + 4.0 * fm * cos(tm) + f[i] * cos(t1)) / 6.0;
        if (t0 >= 0.5 * UWOC_PI)
            back += h * (f[i - 1] + 4.0 * fm + f[i]) / 6.0;
        else if (t1 > 0.5 * UWOC_PI) {
            /* cell straddling 90 degrees: split it there */
            double tq = 0.5 * UWOC_PI;
            double tb = 0.5 * (tq + t1);
            double fq = 2.0 * UWOC_PI * uwoc_phase_pdf(p, tq);
            double fb = 2.0 * UWOC_PI * uwoc_phase_pdf(p, tb) * sin(tb);
            back += (t1 - tq) * (fq + 4.0 * fb + f[i]) / 6.0;
        }
        ph->cdf[i] = acc;
    }
    ph->norm = acc;
    ph->g_mean = m1 / acc;
    ph->bb = back / acc;
    for (int i = 0; i < n; i++)
        ph->cdf[i] /= acc;
    ph->cdf[n - 1] = 1.0;
}

static inline void hg_sample(double g, double u, double *ct)
{
    if (fabs(g) < 1e-6) {
        *ct = 2.0 * u - 1.0;
        return;
    }
    double t = (1.0 - g * g) / (1.0 - g + 2.0 * g * u);
    double c = (1.0 + g * g - t * t) / (2.0 * g);
    *ct = c > 1.0 ? 1.0 : (c < -1.0 ? -1.0 : c);
}

void uwoc_phase_sample(const uwoc_phase *ph, uwoc_rng *r, double *ct, double *st)
{
    const uwoc_phase_params *p = &ph->p;
    if (p->kind == UWOC_PH_HG) {
        hg_sample(p->g, uwoc_rng_u(r), ct);
        *st = sqrt(1.0 - *ct * *ct);
        return;
    }
    if (p->kind == UWOC_PH_TTHG) {
        if (uwoc_rng_u(r) < p->alpha)
            hg_sample(p->g1, uwoc_rng_u(r), ct);
        else
            hg_sample(-p->g2, uwoc_rng_u(r), ct);
        *st = sqrt(1.0 - *ct * *ct);
        return;
    }
    /* Tabulated inverse CDF on the log grid. */
    double u = uwoc_rng_u(r), th;
    if (u <= ph->cdf[0]) {
        th = ph->theta[0] * pow(u / ph->cdf[0], 1.0 / (1.0 + ph->slope0));
    } else {
        int lo = 0, hi = UWOC_PH_TAB - 1;
        while (hi - lo > 1) {
            int mid = (lo + hi) >> 1;
            if (ph->cdf[mid] < u)
                lo = mid;
            else
                hi = mid;
        }
        double c0 = ph->cdf[lo], c1 = ph->cdf[hi];
        double w = c1 > c0 ? (u - c0) / (c1 - c0) : 0.5;
        th = ph->theta[lo] + w * (ph->theta[hi] - ph->theta[lo]);
    }
    *ct = cos(th);
    *st = sin(th);
}
