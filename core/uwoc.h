/*
 * uwoc.h - Underwater wireless optical communication (UWOC) channel simulator.
 *
 * The link is modelled as a Hammerstein-Wiener black box:
 *
 *     y(t) = g_rx( (h_t * g_tx(x))(t) ) + n(t)
 *
 * g_tx, g_rx : static nonlinearities of the transmitter and the detector
 * h_t        : linear part (water + front-end bandwidth), from Monte Carlo
 *              photon transport, times a slow fading gain
 * n          : signal-dependent detector noise
 *
 * Units are SI throughout (m, s, W, A, rad) unless a name says otherwise.
 */
#ifndef UWOC_H
#define UWOC_H

#include <stddef.h>
#include <stdint.h>

#define UWOC_C0 299792458.0
#define UWOC_Q 1.602176634e-19
#define UWOC_KB 1.380649e-23
#define UWOC_PI 3.14159265358979323846

/* ------------------------------------------------------------------ RNG */

typedef struct {
    uint64_t s[4];
} uwoc_rng;

void uwoc_rng_seed(uwoc_rng *r, uint64_t seed);

static inline uint64_t uwoc_rng_next(uwoc_rng *r)
{ /* xoshiro256++ */
    uint64_t *s = r->s;
    uint64_t x = s[0] + s[3];
    const uint64_t result = ((x << 23) | (x >> 41)) + s[0];
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = (s[3] << 45) | (s[3] >> 19);
    return result;
}

/* uniform in [0,1) */
static inline double uwoc_rng_u(uwoc_rng *r)
{
    return (double)(uwoc_rng_next(r) >> 11) * 0x1.0p-53;
}

/* uniform in (0,1], safe as the argument of log() */
static inline double uwoc_rng_u1(uwoc_rng *r)
{
    return 1.0 - uwoc_rng_u(r);
}

double uwoc_rng_normal(uwoc_rng *r);

/* ---------------------------------------------------------------- Water */

typedef struct {
    const char *id;
    const char *label;
    double a; /* absorption  [1/m] */
    double b; /* scattering  [1/m] */
} uwoc_water;

/* Canonical water types of the UWOC literature (blue-green window). */
const uwoc_water *uwoc_water_presets(int *count);
const uwoc_water *uwoc_water_find(const char *id);

/* ------------------------------------------------------ Phase functions */

typedef enum {
    UWOC_PH_HG = 0,   /* Henyey-Greenstein, one parameter            */
    UWOC_PH_TTHG = 1, /* two-term HG: forward lobe + backward lobe   */
    UWOC_PH_FF = 2    /* Fournier-Forand                             */
} uwoc_phase_kind;

typedef struct {
    int kind;
    double g;             /* HG asymmetry                               */
    double alpha, g1, g2; /* TTHG: alpha*HG(g1) + (1-alpha)*HG(-g2)     */
    double n, mu;         /* FF: relative refractive index, Junge slope */
} uwoc_phase_params;

#define UWOC_PH_TAB 2048

typedef struct {
    uwoc_phase_params p;
    double theta[UWOC_PH_TAB]; /* log-spaced grid [rad]                  */
    double cdf[UWOC_PH_TAB];   /* normalised cumulative probability      */
    double slope0;             /* d ln(p sin) / d ln(theta) below grid   */
    double norm;               /* raw 2*pi*int p sin(theta) dtheta (~1)  */
    double g_mean;             /* <cos theta>                            */
    double bb;                 /* backscatter fraction                   */
} uwoc_phase;

uwoc_phase_params uwoc_phase_default(int kind);
/* Normalised phase function p(theta) [1/sr]. */
double uwoc_phase_pdf(const uwoc_phase_params *p, double theta);
void uwoc_phase_init(uwoc_phase *ph, const uwoc_phase_params *p);
/* Draw a scattering angle; returns cos and sin of it. */
void uwoc_phase_sample(const uwoc_phase *ph, uwoc_rng *r, double *ct, double *st);

/* ---------------------------------------------------------- Monte Carlo */

typedef enum { UWOC_SRC_LASER = 0, UWOC_SRC_LED = 1 } uwoc_source_kind;

typedef struct {
    double a, b; /* [1/m] */
    uwoc_phase_params phase;
    int source;
    double w0;             /* 1/e^2 radius of the source [m]              */
    double div;            /* laser: 1/e^2 half-angle divergence [rad]    */
    double led_half_angle; /* LED: semi-angle at half power [rad]         */
    double range;          /* transmitter-receiver distance [m]           */
    double rx_radius;      /* aperture radius [m]                         */
    double rx_fov;         /* half-angle field of view [rad]              */
    double rx_offset;      /* lateral offset of the receiver [m]          */
    double n_water;        /* refractive index                            */
    double map_halfwidth;  /* half width of the side-view map [m]         */
    uint64_t photons;
    uint64_t seed;
    int threads;
} uwoc_mc_params;

#define UWOC_RAD_BINS 72
#define UWOC_MAP_NZ 300
#define UWOC_MAP_NX 101
#define UWOC_NPATHS 160
#define UWOC_PATH_MAXV 40

typedef struct {
    uwoc_mc_params p;
    uwoc_phase ph;
    /* photons accepted by the aperture and the field of view */
    size_t ndet;
    float *excess;  /* path length in excess of the range [m] */
    uint8_t *order; /* number of scattering events (255 = 255 or more) */
    /* irradiance on the receiver plane, radial about the beam axis */
    double rad_edges[UWOC_RAD_BINS + 1]; /* [m] */
    double rad_w[UWOC_RAD_BINS];         /* fraction of launched power per ring */
    /* side view: track-length fluence projected on the x-z plane */
    float *map; /* UWOC_MAP_NZ * UWOC_MAP_NX, [1/m] per unit power */
    uint64_t map_photons;
    /* a few complete trajectories, for display */
    int npaths;
    int path_len[UWOC_NPATHS];
    float (*path)[UWOC_PATH_MAXV][3]; /* x, z, cumulative path length */
    uint64_t events; /* scattering events simulated */
    double elapsed_s;
} uwoc_mc_result;

uwoc_mc_params uwoc_mc_default(void);
/* Returns 0 on success. The result must be released with uwoc_mc_free. */
int uwoc_mc_run(const uwoc_mc_params *p, uwoc_mc_result *out);
void uwoc_mc_free(uwoc_mc_result *r);

/* Fraction of the launched power that an unscattered, unabsorbed beam puts
 * inside the aperture (geometry and pointing only). */
double uwoc_geom_fraction(const uwoc_mc_params *p);

/* -------------------------------------------------- Channel descriptors */

#define UWOC_H_BINS 140 /* 20 per decade, 0.1 ps .. 1 us */
#define UWOC_H_TMIN 1e-13
#define UWOC_H_TMAX 1e-6
#define UWOC_ORDERS 12
#define UWOC_F_BINS 61

typedef struct {
    double v;              /* speed of light in the water [m/s]           */
    double h0;             /* DC gain: received / transmitted power       */
    double h0_err;         /* one-sigma statistical error of h0           */
    double h0_ballistic;   /* part carried by unscattered photons         */
    double mean_excess_s;  /* mean delay after the first arrival          */
    double tau_rms_s;      /* RMS delay spread                            */
    double beer_lambert;   /* exp(-c d) * geometry: single-scatter-free   */
    double geom;           /* geometry and pointing only                  */
    double bw3db_hz;       /* electrical -3 dB bandwidth (0 = beyond grid)*/
    double h_t[UWOC_H_BINS + 1]; /* bin edges [s]                         */
    double h[UWOC_H_BINS];       /* scattered part of h(t) [1/s]          */
    double order_w[UWOC_ORDERS]; /* share of h0 per scattering order      */
    double f[UWOC_F_BINS];       /* [Hz]                                  */
    double hf[UWOC_F_BINS];      /* |H(f)| / H(0)                         */
} uwoc_channel;

void uwoc_channel_compute(const uwoc_mc_result *mc, uwoc_channel *ch);
/* Discrete impulse response sampled at dt. Returns the number of taps
 * (<= maxtaps); *lost receives the fraction of h0 beyond the last tap. */
int uwoc_channel_fir(const uwoc_mc_result *mc, double dt, double *taps, int maxtaps,
                     double *lost);

/* --------------------------------------------------------------- Fading */

typedef enum {
    UWOC_FD_NONE = 0,
    UWOC_FD_LOGNORMAL = 1,  /* weak turbulence                       */
    UWOC_FD_GAMMAGAMMA = 2, /* weak to strong turbulence             */
    UWOC_FD_EGG = 3         /* exponential-generalised Gamma: bubbles */
} uwoc_fading_kind;

typedef struct {
    int kind;
    double si;                /* lognormal: scintillation index       */
    double gg_alpha, gg_beta; /* Gamma-Gamma                          */
    double egg_w, egg_lambda, egg_a, egg_b, egg_c;
    double rho;               /* correlation between consecutive samples */
} uwoc_fading_params;

uwoc_fading_params uwoc_fading_default(int kind);
/* Probability density of the (unnormalised) irradiance. */
double uwoc_fading_pdf(const uwoc_fading_params *p, double x);
/* Theoretical mean and scintillation index of the density. */
void uwoc_fading_moments(const uwoc_fading_params *p, double *mean, double *si);
/* Correlated series of irradiance, normalised to unit mean. */
void uwoc_fading_series(const uwoc_fading_params *p, uint64_t seed, int n, double *out);

/* ----------------------------------------------------------------- Link */

typedef enum { UWOC_MOD_OOK = 0, UWOC_MOD_PAM4 = 1 } uwoc_modulation;
typedef enum { UWOC_PAT_RANDOM = 0, UWOC_PAT_PULSE = 1 } uwoc_pattern;

typedef struct {
    int modulation;
    int pattern;
    double bitrate; /* [bit/s] */
    int nsym;
    int sps;             /* samples per symbol                            */
    double ptx_w;        /* mean optical power                            */
    double mod_index;    /* 0..1                                          */
    double tx_sat_ratio; /* source saturation power / mean power; 0 = off */
    double tx_bw_hz;     /* 0 = unlimited                                 */
    double rx_bw_hz;     /* 0 = 0.75 x symbol rate                        */
    double resp;         /* responsivity at unity gain [A/W]              */
    double gain;         /* internal gain M                               */
    double excess;       /* excess noise factor F                         */
    double idark;        /* primary dark current [A]                      */
    double rx_sat_w;     /* optical power that saturates the detector; 0 = off */
    double pbg_w;        /* background optical power on the detector      */
    double temp_k, rload;
    uint64_t seed;
} uwoc_link_params;

typedef struct {
    const char *id;
    const char *label;
    double resp, gain, excess, idark, rx_sat_w;
} uwoc_detector;

const uwoc_detector *uwoc_detector_presets(int *count);
const uwoc_detector *uwoc_detector_find(const char *id);

typedef struct {
    uwoc_link_params p;
    int n;         /* samples                                             */
    double dt;     /* sample period [s]                                   */
    int levels;    /* 2 or 4                                              */
    int *sym;      /* transmitted symbol index per symbol                 */
    double *tx;    /* optical power after g_tx [W]                        */
    double *u;     /* optical power on the detector, unit fading [W]      */
    double rx_bw;  /* noise bandwidth actually used [Hz]                  */
    int delay;     /* sample index of the first decision instant          */
    int ntaps;
    double taps_lost;
} uwoc_link;

typedef struct {
    double ber;          /* semi-analytic bit error rate                  */
    double q;            /* worst adjacent-level Q factor                 */
    double prx_w;        /* mean optical power on the detector            */
    double mu[4];        /* mean decision level per symbol [A]            */
    double thr[3];       /* decision thresholds [A]                       */
    double sigma_shot;   /* rms at the mean level [A]                     */
    double sigma_thermal;
    double snr_db;       /* electrical, modulation power / noise power    */
} uwoc_decision;

uwoc_link_params uwoc_link_default(void);
/* Runs g_tx and the linear block. Release with uwoc_link_free. */
int uwoc_link_build(const uwoc_link_params *p, const uwoc_mc_result *mc, uwoc_link *lk);
void uwoc_link_free(uwoc_link *lk);
/* Detector output for a fading gain: noiseless current and, when noisy is
 * not NULL, the same with noise. Arrays have lk->n samples. */
void uwoc_link_detect(const uwoc_link *lk, double fade, double *clean, double *noisy);
/* Error rate for a fading gain, from the noiseless decision samples and the
 * noise variance at each of them. */
void uwoc_link_decide(const uwoc_link *lk, double fade, uwoc_decision *d);

#endif
