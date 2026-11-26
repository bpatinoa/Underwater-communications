/* Validation of the core against closed forms and published values. */
#include "../core/uwoc.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int fails = 0;

static void check(const char *what, double got, double want, double tol)
{
    int ok = fabs(got - want) <= tol;
    printf("%s %-58s got %-12.6g want %-12.6g (tol %.2g)\n", ok ? "ok  " : "FAIL", what, got,
           want, tol);
    if (!ok)
        fails++;
}

static void test_phase(void)
{
    uwoc_phase ph;
    uwoc_phase_params p = uwoc_phase_default(UWOC_PH_HG);
    uwoc_phase_init(&ph, &p);
    double g = p.g;
    double bb = (1 - g) / (2 * g) * ((1 + g) / sqrt(1 + g * g) - 1); /* closed form */
    check("HG normalisation", ph.norm, 1.0, 1e-5);
    check("HG <cos> equals g", ph.g_mean, g, 1e-5);
    check("HG backscatter fraction, closed form", ph.bb, bb, 1e-6);

    p = uwoc_phase_default(UWOC_PH_FF);
    uwoc_phase_init(&ph, &p);
    check("FF normalisation (n=1.10, mu=3.5835)", ph.norm, 1.0, 2e-3);
    check("FF backscatter fraction (Mobley 2002: 0.0183)", ph.bb, 0.0183, 2e-4);
    check("FF asymmetry", ph.g_mean, 0.930, 5e-3);
    double ff180 = uwoc_phase_pdf(&p, UWOC_PI);
    double ff01 = uwoc_phase_pdf(&p, 0.1 * UWOC_PI / 180);

    /* sampled moments must match the tabulated ones */
    uwoc_rng r;
    uwoc_rng_seed(&r, 3);
    double sc = 0, sb = 0;
    const int N = 4000000;
    for (int i = 0; i < N; i++) {
        double ct, st;
        uwoc_phase_sample(&ph, &r, &ct, &st);
        sc += ct;
        sb += ct < 0;
    }
    check("FF sampler: <cos>", sc / N, ph.g_mean, 5e-4);
    check("FF sampler: backscatter fraction", sb / N, ph.bb, 3e-4);

    p = uwoc_phase_default(UWOC_PH_HG);
    check("HG / FF at 180 deg is about one half", uwoc_phase_pdf(&p, UWOC_PI) / ff180, 0.5, 0.1);
    check("FF / HG at 0.1 deg is about sixty", ff01 / uwoc_phase_pdf(&p, 0.1 * UWOC_PI / 180),
          60.0, 10.0);

    p = uwoc_phase_default(UWOC_PH_TTHG);
    uwoc_phase_init(&ph, &p);
    check("TTHG normalisation", ph.norm, 1.0, 1e-5);
    check("TTHG backscatter fraction", ph.bb, 0.0186, 2e-4);
    check("TTHG asymmetry", ph.g_mean, 0.993 * 0.938 - 0.007 * 0.311, 1e-5);
}

static void test_mc(void)
{
    uwoc_mc_result mc;
    uwoc_channel ch;

    /* 1. Absorbing water without scattering: Beer-Lambert times geometry. */
    uwoc_mc_params p = uwoc_mc_default();
    p.a = 0.2, p.b = 0.0, p.range = 10, p.div = 2e-3, p.rx_radius = 0.02;
    p.photons = 2000000;
    uwoc_mc_run(&p, &mc);
    uwoc_channel_compute(&mc, &ch);
    double geom = 1 - exp(-2 * 0.02 * 0.02 / (1e-6 + 100 * 4e-6));
    check("no scattering: H0 = exp(-a d) * geometry", ch.h0, exp(-2.0) * geom, 4 * ch.h0_err);
    check("no scattering: closed-form geometry", ch.geom, geom, 1e-12);
    check("no scattering: ballistic fraction is 1", ch.h0_ballistic / ch.h0, 1.0, 1e-12);
    uwoc_mc_free(&mc);

    /* 2. Ballistic component in scattering water is exp(-c d) * geometry. */
    p = uwoc_mc_default();
    p.a = 0.179, p.b = 0.219, p.range = 8, p.rx_radius = 0.05, p.photons = 4000000;
    uwoc_mc_run(&p, &mc);
    uwoc_channel_compute(&mc, &ch);
    check("coastal: ballistic part = Beer-Lambert", ch.h0_ballistic, ch.beer_lambert,
          4 * ch.h0_err);
    check("coastal: total exceeds Beer-Lambert", ch.h0 > ch.beer_lambert, 1, 0);
    /* 3. Energy on the whole plane is bounded by absorption alone. */
    double plane = 0;
    for (int i = 0; i < UWOC_RAD_BINS; i++)
        plane += mc.rad_w[i];
    check("coastal: plane power below exp(-a d)", plane < exp(-0.179 * 8), 1, 0);
    check("coastal: plane power above exp(-c d)", plane > exp(-0.398 * 8), 1, 0);
    /* 4. The FIR taps carry the same energy as H0. */
    double taps[2048], lost, sum = 0;
    int nt = uwoc_channel_fir(&mc, 1e-11, taps, 2048, &lost);
    for (int i = 0; i < nt; i++)
        sum += taps[i];
    check("FIR taps sum to H0", sum / (1 - lost), ch.h0, 1e-9 * ch.h0 + 1e-15);
    uwoc_mc_free(&mc);

    /* 5. Pointing: Gaussian beam, offset receiver, small aperture. */
    p = uwoc_mc_default();
    p.a = 0, p.b = 0, p.range = 20, p.div = 5e-3, p.rx_radius = 0.01, p.rx_offset = 0.05;
    p.photons = 4000000;
    uwoc_mc_run(&p, &mc);
    uwoc_channel_compute(&mc, &ch);
    double wd2 = 1e-6 + 400 * 25e-6;
    double approx = 2 * 1e-4 / wd2 * exp(-2 * 0.05 * 0.05 / wd2);
    check("pointing: MC against numerical geometry", ch.h0, ch.geom, 4 * ch.h0_err);
    check("pointing: small-aperture closed form", ch.geom, approx, 0.02 * approx);
    uwoc_mc_free(&mc);

    /* 6. LED: generalised Lambertian, point source. */
    p = uwoc_mc_default();
    p.source = UWOC_SRC_LED, p.w0 = 1e-4, p.a = 0, p.b = 0, p.range = 2, p.rx_radius = 0.1;
    p.led_half_angle = 20 * UWOC_PI / 180, p.photons = 2000000;
    uwoc_mc_run(&p, &mc);
    uwoc_channel_compute(&mc, &ch);
    check("LED: MC against cos^m closed form", ch.h0, ch.geom, 4 * ch.h0_err);
    uwoc_mc_free(&mc);

    /* 7. Turbid water: delay spread appears and grows with range. */
    p = uwoc_mc_default();
    p.a = 0.295, p.b = 1.875, p.rx_radius = 0.1, p.photons = 1000000;
    p.range = 4;
    uwoc_mc_run(&p, &mc);
    uwoc_channel_compute(&mc, &ch);
    double t4 = ch.tau_rms_s;
    uwoc_mc_free(&mc);
    p.range = 8;
    uwoc_mc_run(&p, &mc);
    uwoc_channel_compute(&mc, &ch);
    check("harbor: tau_RMS grows with range", ch.tau_rms_s > t4 && t4 > 0, 1, 0);
    printf("     harbor 8 m: H0 = %.3g (%.1f dB), Beer-Lambert %.3g, tau_RMS = %.3g ns, "
           "%zu detections in %.2f s\n",
           ch.h0, 10 * log10(ch.h0), ch.beer_lambert, ch.tau_rms_s * 1e9, mc.ndet, mc.elapsed_s);
    uwoc_mc_free(&mc);
}

static void test_fading(void)
{
    enum { N = 400000 };
    double *x = malloc(N * sizeof *x);
    for (int kind = 1; kind <= 3; kind++) {
        uwoc_fading_params p = uwoc_fading_default(kind);
        p.rho = 0.0;
        double si;
        uwoc_fading_moments(&p, NULL, &si);
        uwoc_fading_series(&p, 11, N, x);
        double m = 0, m2 = 0;
        for (int i = 0; i < N; i++)
            m += x[i], m2 += x[i] * x[i];
        m /= N, m2 /= N;
        char name[64];
        snprintf(name, sizeof name, "fading %d: unit mean", kind);
        check(name, m, 1.0, 0.01);
        snprintf(name, sizeof name, "fading %d: scintillation index", kind);
        check(name, m2 / (m * m) - 1, si, 0.03 * si + 0.003);
    }
    uwoc_fading_params p = uwoc_fading_default(UWOC_FD_EGG);
    double mean, si;
    uwoc_fading_moments(&p, &mean, &si);
    check("EGG 2.4 L/min: scintillation index (Zedini 2019: 0.1484)", si, 0.1484, 2e-3);
    check("EGG 2.4 L/min: mean", mean, 1.0, 2e-3);
    free(x);
}

static void test_link(void)
{
    /* Ideal channel and a thermal-noise-limited PIN: BER = Q(swing / sigma). */
    uwoc_mc_params mp = uwoc_mc_default();
    mp.a = 0.1, mp.b = 0, mp.range = 5, mp.rx_radius = 0.05, mp.photons = 200000;
    uwoc_mc_result mc;
    uwoc_mc_run(&mp, &mc);
    uwoc_channel ch;
    uwoc_channel_compute(&mc, &ch);

    uwoc_link_params lp = uwoc_link_default();
    const uwoc_detector *pin = uwoc_detector_find("pin");
    lp.resp = pin->resp, lp.gain = 1, lp.excess = 1, lp.idark = 0;
    lp.bitrate = 1e8, lp.rx_bw_hz = 1e9; /* wide filter: no ISI */
    lp.mod_index = 1.0;
    lp.ptx_w = 2.2e-5 / ch.h0; /* a few microwatts on the detector */
    uwoc_link lk;
    uwoc_link_build(&lp, &mc, &lk);
    uwoc_decision d;
    uwoc_link_decide(&lk, 1.0, &d);
    double i1 = 2 * lp.resp * 2.2e-5;
    double st = sqrt(4 * UWOC_KB * 300 * 1e9 / 50);
    double s1 = sqrt(st * st + 2 * UWOC_Q * i1 * 1e9);
    double q = i1 / (s1 + st);
    double ptx_mean = 0;
    for (int i = 0; i < lk.n; i++)
        ptx_mean += lk.tx[i] / lk.n;
    check("link: mean received power = H0 * mean sent power", d.prx_w, ch.h0 * ptx_mean,
          1e-3 * ch.h0 * ptx_mean);
    check("link: Q factor of OOK", d.q, q, 0.01 * q);
    check("link: BER = Q(q)", log10(d.ber), log10(0.5 * erfc(q / sqrt(2))), 0.05);
    uwoc_link_decide(&lk, 0.5, &d);
    check("link: a 3 dB fade halves the received power", d.prx_w, 0.5 * ch.h0 * ptx_mean,
          1e-3 * ch.h0 * ptx_mean);

    /* Saturation flattens the top level. */
    lp.tx_sat_ratio = 1.0;
    uwoc_link lk2;
    uwoc_link_build(&lp, &mc, &lk2);
    double hi = 0;
    for (int i = 0; i < lk2.n; i++)
        if (lk2.tx[i] > hi)
            hi = lk2.tx[i];
    check("link: source saturation caps the peak", hi < 1.0 * lp.ptx_w && hi > 0.8 * lp.ptx_w, 1,
          0);
    uwoc_link_free(&lk);
    uwoc_link_free(&lk2);
    uwoc_mc_free(&mc);
}

int main(void)
{
    test_phase();
    test_mc();
    test_fading();
    test_link();
    printf("\n%s\n", fails ? "FAILED" : "all checks passed");
    return fails != 0;
}
