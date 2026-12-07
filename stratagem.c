#define _POSIX_C_SOURCE 200809L

#include <dirent.h>
#include <errno.h>
#include <inttypes.h>
#include <libgen.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double re, im; } Complex;

typedef struct {
    double freq;
    double re;
    double im;
} CalPoint;

typedef struct {
    CalPoint *p;
    int n;
} Calibration;

typedef struct {
    char *path;
    char *out_dir;
    int segment_size;
    int no_high;
    int no_low;
} Job;

typedef struct {
    Calibration *cal;
    int cal_count;
    pthread_mutex_t mutex;
    Job *jobs;
    int job_count;
    int next_job;
} WorkerPool;

static char *join_path(const char *dir, const char *name) {
    size_t dl = strlen(dir), nl = strlen(name);
    int slash = dl > 0 && dir[dl - 1] != '/';
    char *out = malloc(dl + (slash ? 1 : 0) + nl + 1);
    if (!out) return NULL;
    sprintf(out, "%s%s%s", dir, slash ? "/" : "", name);
    return out;
}

static int is_directory(const char *path) {
    struct stat st;
    return stat(path, &st) == 0 && S_ISDIR(st.st_mode);
}

static uint16_t read_u16(FILE *f) {
    unsigned char b[2];
    if (fread(b, 1, 2, f) != 2) return 0;
    return (uint16_t)b[0] | ((uint16_t)b[1] << 8);
}

static int16_t read_i16(FILE *f) {
    return (int16_t)read_u16(f);
}

static void fft(Complex *a, int n) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            Complex t = a[i];
            a[i] = a[j];
            a[j] = t;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = -2.0 * M_PI / len;
        Complex wl = {cos(ang), sin(ang)};
        for (int i = 0; i < n; i += len) {
            Complex w = {1.0, 0.0};
            for (int j = 0; j < len / 2; j++) {
                Complex u = a[i + j];
                Complex x = a[i + j + len / 2];
                Complex v = {x.re * w.re - x.im * w.im,
                             x.re * w.im + x.im * w.re};
                a[i + j] = (Complex){u.re + v.re, u.im + v.im};
                a[i + j + len / 2] = (Complex){u.re - v.re, u.im - v.im};
                double wr = w.re * wl.re - w.im * wl.im;
                w.im = w.re * wl.im + w.im * wl.re;
                w.re = wr;
            }
        }
    }
}

static void ifft(Complex *a, int n) {
    for (int i = 0; i < n; i++) a[i].im = -a[i].im;
    fft(a, n);
    for (int i = 0; i < n; i++) {
        a[i].re /= n;
        a[i].im = -a[i].im / n;
    }
}

static int load_calibrations(const char *dir, Calibration *cal, int *cal_count) {
    char *tbl = join_path(dir, "SENSORS.TBL");
    FILE *f = fopen(tbl, "r");
    free(tbl);
    if (!f) return -1;

    char names[14][256];
    int count = 0;
    while (count < 14 && fscanf(f, "%255s", names[count]) == 1) count++;
    fclose(f);

    for (int k = 0; k < count; k++) {
        char *path = join_path(dir, names[k]);
        FILE *cf = fopen(path, "r");
        if (!cf) {
            fprintf(stderr, "Arquivo de calibracao nao encontrado: %s\n", path);
            free(path);
            return -2;
        }
        cal[k].p = NULL;
        cal[k].n = 0;
        double row[6];
        while (fscanf(cf, "%lf %lf %lf %lf %lf %lf",
                      &row[0], &row[1], &row[2], &row[3], &row[4], &row[5]) == 6) {
            cal[k].p = realloc(cal[k].p, (cal[k].n + 1) * sizeof(CalPoint));
            if (!cal[k].p) { fclose(cf); free(path); return -3; }
            cal[k].p[cal[k].n].freq = row[0];
            cal[k].p[cal[k].n].re = row[1];
            cal[k].p[cal[k].n].im = row[2];
            cal[k].n++;
        }
        fclose(cf);
        free(path);
    }
    *cal_count = count;
    return count == 14 ? 0 : -4;
}

static double max_magnitude2(double re, double im) {
    return re * re + im * im;
}

static void apply_gain_filters(Calibration *cal, int channel, uint16_t gain,
                               int xlength, int ylength, Calibration *out) {
    (void)xlength;
    (void)ylength;

    /* C1-C4 are initialized by the caller. */
    out->n = cal[13].n;

    if (channel == 1 || channel == 3) {
        if (gain & (1u << 0)) {
            for (int i = 0; i < out->n; i++) {
                double ar = out->p[i].re, ai = out->p[i].im;
                double br = cal[10].p[i].re, bi = cal[10].p[i].im;
                out->p[i].re = ar * br - ai * bi;
                out->p[i].im = ar * bi + ai * br;
            }
        }
        if (gain & (1u << 1)) {
            for (int i = 0; i < out->n; i++) {
                double ar = out->p[i].re, ai = out->p[i].im;
                double br = cal[11].p[i].re, bi = cal[11].p[i].im;
                out->p[i].re = ar * br - ai * bi;
                out->p[i].im = ar * bi + ai * br;
            }
        }
        if (gain & (1u << 2)) {
            for (int i = 0; i < out->n; i++) {
                double ar = out->p[i].re, ai = out->p[i].im;
                double br = cal[9].p[i].re, bi = cal[9].p[i].im;
                out->p[i].re = ar * br - ai * bi;
                out->p[i].im = ar * bi + ai * br;
            }
        }
        if (gain & (1u << 3)) {
            for (int i = 0; i < out->n; i++) {
                out->p[i].re /= 10.0;
                out->p[i].im /= 10.0;
            }
        }
    }

    if (gain & (1u << 6)) {
        int table = channel == 0 ? 4 : channel == 1 ? 5 : channel == 2 ? 6 : 7;
        for (int i = 0; i < out->n; i++) {
            double mag = sqrt(max_magnitude2(cal[table].p[i].re, cal[table].p[i].im));
            if (mag > 0.0) { out->p[i].re /= mag; out->p[i].im /= mag; }
        }
    }
    if (gain & (1u << 7)) {
        int table = channel == 0 ? 0 : channel == 1 ? 1 : channel == 2 ? 2 : 3;
        for (int i = 0; i < out->n; i++) {
            double mag = sqrt(max_magnitude2(cal[table].p[i].re, cal[table].p[i].im));
            if (mag > 0.0) { out->p[i].re /= mag; out->p[i].im /= mag; }
        }
    }
    if (gain & (1u << 8)) {
        int table = channel == 0 ? 4 : channel == 1 ? 5 : channel == 2 ? 6 : 7;
        for (int i = 0; i < out->n; i++) {
            out->p[i].re *= 10.0 * cal[table].p[i].re;
            out->p[i].im *= 10.0 * cal[table].p[i].im;
        }
    }

    if (channel == 0 || channel == 2) {
        if (gain & (1u << 9)) {
            for (int i = 0; i < out->n; i++) {
                double ar = out->p[i].re, ai = out->p[i].im;
                double br = cal[11].p[i].re, bi = cal[11].p[i].im;
                out->p[i].re = ar * br - ai * bi;
                out->p[i].im = ar * bi + ai * br;
            }
        }
        if (gain & (1u << 10)) {
            for (int i = 0; i < out->n; i++) {
                double ar = out->p[i].re, ai = out->p[i].im;
                double br = cal[12].p[i].re, bi = cal[12].p[i].im;
                out->p[i].re = ar * br - ai * bi;
                out->p[i].im = ar * bi + ai * br;
            }
        }
        if (gain & (1u << 11)) {
            for (int i = 0; i < out->n; i++) {
                double ar = out->p[i].re, ai = out->p[i].im;
                double br = cal[10].p[i].re, bi = cal[10].p[i].im;
                out->p[i].re = ar * br - ai * bi;
                out->p[i].im = ar * bi + ai * br;
            }
        }
        if (gain & (1u << 12)) {
            for (int i = 0; i < out->n; i++) {
                out->p[i].re /= 10.0;
                out->p[i].im /= 10.0;
            }
        }
    }
}

static void natural_spline(const double *x, const double *y, int n,
                           double *b, double *c, double *d) {
    double *h = calloc(n, sizeof(double));
    double *alpha = calloc(n, sizeof(double));
    double *l = calloc(n, sizeof(double));
    double *mu = calloc(n, sizeof(double));
    double *z = calloc(n, sizeof(double));
    if (!h || !alpha || !l || !mu || !z) exit(2);

    for (int i = 0; i < n - 1; i++) h[i] = x[i + 1] - x[i];
    l[0] = 1.0;
    for (int i = 1; i < n - 1; i++) {
        l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
        mu[i] = h[i] / l[i];
        alpha[i] = 3.0 * (y[i + 1] - y[i]) / h[i]
                 - 3.0 * (y[i] - y[i - 1]) / h[i - 1];
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    l[n - 1] = 1.0;
    z[n - 1] = 0.0;
    c[n - 1] = 0.0;
    for (int j = n - 2; j >= 0; j--) {
        c[j] = z[j] - mu[j] * c[j + 1];
        b[j] = (y[j + 1] - y[j]) / h[j]
             - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0;
        d[j] = (c[j + 1] - c[j]) / (3.0 * h[j]);
    }
    free(h); free(alpha); free(l); free(mu); free(z);
}

static double spline_eval(const double *x, const double *y,
                          const double *b, const double *c, const double *d,
                          int n, double value) {
    int lo = 0, hi = n - 1;
    if (value <= x[0]) lo = 0;
    else if (value >= x[n - 1]) lo = n - 2;
    else {
        while (hi - lo > 1) {
            int mid = (lo + hi) / 2;
            if (x[mid] > value) hi = mid;
            else lo = mid;
        }
    }
    double dx = value - x[lo];
    return y[lo] + b[lo] * dx + c[lo] * dx * dx + d[lo] * dx * dx * dx;
}

static Complex *interpolate_calibration(Calibration *cal, int channel,
                                        uint16_t gain, int xlength, int ylength,
                                        const double *frequencies, int positive_count) {
    int n = cal[13].n;
    Calibration out;
    out.n = n;
    out.p = malloc(n * sizeof(CalPoint));
    if (!out.p) exit(2);

    for (int i = 0; i < n; i++) {
        double mag2 = max_magnitude2(cal[13].p[i].re, cal[13].p[i].im);
        double r = mag2 > 0.0 ? 135.0 * cal[13].p[i].re / mag2 : 0.0;
        double im = mag2 > 0.0 ? 135.0 * cal[13].p[i].im / mag2 : 0.0;
        if (channel == 1) { r *= 1e-8 * xlength; im *= 1e-8 * xlength; }
        if (channel == 3) { r *= 1e-8 * ylength; im *= 1e-8 * ylength; }
        out.p[i].freq = cal[13].p[i].freq;
        out.p[i].re = r;
        out.p[i].im = im;
    }

    apply_gain_filters(cal, channel, gain, xlength, ylength, &out);

    double *logmag = malloc(n * sizeof(double));
    double *phase = malloc(n * sizeof(double));
    double *freq = malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) {
        freq[i] = out.p[i].freq;
        double mag2 = max_magnitude2(out.p[i].re, out.p[i].im);
        logmag[i] = mag2 > 0.0 ? 0.5 * log(mag2) : -700.0;
        phase[i] = atan2(out.p[i].im, out.p[i].re);
    }

    double *bm = calloc(n, sizeof(double));
    double *cm = calloc(n, sizeof(double));
    double *dm = calloc(n, sizeof(double));
    double *bp = calloc(n, sizeof(double));
    double *cp = calloc(n, sizeof(double));
    double *dp = calloc(n, sizeof(double));
    natural_spline(freq, logmag, n, bm, cm, dm);
    natural_spline(freq, phase, n, bp, cp, dp);

    Complex *result = calloc(positive_count, sizeof(Complex));
    if (!result) exit(2);
    for (int i = 0; i < positive_count; i++) {
        double lm = spline_eval(freq, logmag, bm, cm, dm, n, frequencies[i]);
        double ph = spline_eval(freq, phase, bp, cp, dp, n, frequencies[i]);
        result[i].re = exp(lm) * cos(ph);
        result[i].im = exp(lm) * sin(ph);
    }

    free(out.p); free(logmag); free(phase); free(freq);
    free(bm); free(cm); free(dm); free(bp); free(cp); free(dp);
    return result;
}

static Complex *mirror_spectrum(Complex *positive, int n, int positive_count) {
    Complex *full = calloc(n, sizeof(Complex));
    if (!full) exit(2);
    for (int i = 0; i < positive_count; i++) full[i] = positive[i];
    for (int i = n / 2 + 1, j = n / 2 - 1; i < n; i++, j--) {
        full[i] = (Complex){positive[j].re, -positive[j].im};
    }
    free(positive);
    return full;
}

static void process_segment(int16_t *rows, int segment_size, int nfft,
                            uint16_t gain, int xlength, int ylength,
                            int samplerate, Calibration *cal,
                            double *ex, double *ey, double *hx, double *hy) {
    Complex *exf = calloc(nfft, sizeof(Complex));
    Complex *eyf = calloc(nfft, sizeof(Complex));
    Complex *hxf = calloc(nfft, sizeof(Complex));
    Complex *hyf = calloc(nfft, sizeof(Complex));
    if (!exf || !eyf || !hxf || !hyf) exit(2);

    double *sum = calloc(4, sizeof(double));
    double *sum1 = calloc(4, sizeof(double));
    double *sum2 = calloc(4, sizeof(double));
    if (!sum || !sum1 || !sum2) exit(2);

    for (int i = 0; i < segment_size; i++) {
        for (int c = 0; c < 4; c++) sum[c] += rows[i * 4 + c];
    }
    for (int i = (1 + segment_size) / 2; i < segment_size; i++) {
        for (int c = 0; c < 4; c++) sum1[c] += rows[i * 4 + c];
    }
    for (int i = 0; i < segment_size / 2; i++) {
        for (int c = 0; c < 4; c++) sum2[c] += rows[i * 4 + c];
    }

    for (int c = 0; c < 4; c++) {
        sum[c] /= segment_size;
        sum1[c] = 2.0 * sum1[c] / segment_size;
        sum2[c] = 2.0 * sum2[c] / segment_size;
    }

    for (int i = 0; i < segment_size; i++) {
        double w = 0.5 * (1.0 - cos(2.0 * M_PI * i / segment_size));
        double base[4];
        for (int c = 0; c < 4; c++) {
            base[c] = rows[i * 4 + c] - sum[c] - sum1[c] + sum2[c];
        }
        exf[i] = (Complex){base[1] * w, 0.0};
        eyf[i] = (Complex){base[3] * w, 0.0};
        hxf[i] = (Complex){base[2] * w, 0.0};
        hyf[i] = (Complex){base[0] * w, 0.0};
    }

    fft(exf, nfft); fft(eyf, nfft); fft(hxf, nfft); fft(hyf, nfft);

    int positive_count = nfft / 2 + 1;
    double *frequencies = malloc(positive_count * sizeof(double));
    for (int i = 0; i < positive_count; i++)
        frequencies[i] = (double)samplerate * i / nfft;

    Complex *c1 = interpolate_calibration(cal, 0, gain, xlength, ylength, frequencies, positive_count);
    Complex *c2 = interpolate_calibration(cal, 1, gain, xlength, ylength, frequencies, positive_count);
    Complex *c3 = interpolate_calibration(cal, 2, gain, xlength, ylength, frequencies, positive_count);
    Complex *c4 = interpolate_calibration(cal, 3, gain, xlength, ylength, frequencies, positive_count);

    Complex *C1 = mirror_spectrum(c1, nfft, positive_count);
    Complex *C2 = mirror_spectrum(c2, nfft, positive_count);
    Complex *C3 = mirror_spectrum(c3, nfft, positive_count);
    Complex *C4 = mirror_spectrum(c4, nfft, positive_count);

    Complex *rx = calloc(nfft, sizeof(Complex));
    Complex *ry = calloc(nfft, sizeof(Complex));
    Complex *rxh = calloc(nfft, sizeof(Complex));
    Complex *ryh = calloc(nfft, sizeof(Complex));
    if (!rx || !ry || !rxh || !ryh) exit(2);

    for (int i = 0; i < nfft; i++) {
        double m;
        m = max_magnitude2(C2[i].re, C2[i].im);
        rx[i].re = m > 0 ? (exf[i].re * C2[i].re - exf[i].im * C2[i].im) / m : 0.0;
        rx[i].im = m > 0 ? (exf[i].re * C2[i].im + exf[i].im * C2[i].re) / m : 0.0;

        m = max_magnitude2(C4[i].re, C4[i].im);
        ry[i].re = m > 0 ? (eyf[i].re * C4[i].re - eyf[i].im * C4[i].im) / m : 0.0;
        ry[i].im = m > 0 ? (eyf[i].re * C4[i].im + eyf[i].im * C4[i].re) / m : 0.0;

        m = max_magnitude2(C3[i].re, C3[i].im);
        rxh[i].re = m > 0 ? (hxf[i].re * C3[i].re - hxf[i].im * C3[i].im) / m : 0.0;
        rxh[i].im = m > 0 ? (hxf[i].re * C3[i].im + hxf[i].im * C3[i].re) / m : 0.0;

        m = max_magnitude2(C1[i].re, C1[i].im);
        ryh[i].re = m > 0 ? (hyf[i].re * C1[i].re - hyf[i].im * C1[i].im) / m : 0.0;
        ryh[i].im = m > 0 ? (hyf[i].re * C1[i].im + hyf[i].im * C1[i].re) / m : 0.0;
    }

    ifft(rx, nfft); ifft(ry, nfft); ifft(rxh, nfft); ifft(ryh, nfft);
    for (int i = 0; i < segment_size; i++) {
        ex[i] = rx[i].re;
        ey[i] = ry[i].re;
        hx[i] = rxh[i].re;
        hy[i] = ryh[i].re;
    }

    free(exf); free(eyf); free(hxf); free(hyf);
    free(C1); free(C2); free(C3); free(C4);
    free(rx); free(ry); free(rxh); free(ryh); free(frequencies);
    free(sum); free(sum1); free(sum2);
}

static int next_power_of_two(int n) {
    int p = 1;
    while (p < n) p <<= 1;
    return p;
}

static void process_file(Job *job, WorkerPool *pool) {
    FILE *in = fopen(job->path, "rb");
    if (!in) { fprintf(stderr, "Nao foi possivel abrir: %s\n", job->path); return; }

    const char *base = strrchr(job->path, '/');
    base = base ? base + 1 : job->path;
    char *high_path = NULL, *low_path = NULL;
    FILE *high = NULL, *low = NULL;

    if (!job->no_high) {
        char name[512]; snprintf(name, sizeof(name), "H%s", base);
        high_path = join_path(job->out_dir, name);
        high = fopen(high_path, "w");
    }
    if (!job->no_low) {
        char name[512]; snprintf(name, sizeof(name), "L%s", base);
        low_path = join_path(job->out_dir, name);
        low = fopen(low_path, "w");
    }

    int n = job->segment_size;
    int nfft = next_power_of_two(n);
    int16_t *rows = malloc(n * 4 * sizeof(int16_t));
    double *ex = malloc(n * sizeof(double));
    double *ey = malloc(n * sizeof(double));
    double *hx = malloc(n * sizeof(double));
    double *hy = malloc(n * sizeof(double));
    if (!rows || !ex || !ey || !hx || !hy) exit(2);

    while (!feof(in)) {
        int16_t decimation = read_i16(in);
        if (feof(in)) break;
        int16_t segment_number = read_i16(in);
        uint16_t gain = read_u16(in);
        int16_t xlength = read_i16(in);
        int16_t ylength = read_i16(in);
        int16_t length = read_i16(in);
        int16_t channels = read_i16(in);
        (void)segment_number;

        if (channels <= 0 || length <= 0) break;
        int64_t count = (int64_t)channels * length;
        int16_t *data = malloc(count * sizeof(int16_t));
        if (!data) exit(2);
        size_t got = fread(data, sizeof(int16_t), count, in);
        if (got != (size_t)count) { free(data); break; }

        int samplerate = (int)(192000.0 / pow(2.0, decimation));
        int rows_count = length < count / channels ? length : count / channels;

        for (int g = 0; g + n <= rows_count; g += n) {
            for (int i = 0; i < n; i++) {
                for (int c = 0; c < channels && c < 4; c++) {
                    rows[i * 4 + c] = data[(g + i) * channels + c];
                }
            }
            process_segment(rows, n, nfft, gain, xlength, ylength, samplerate,
                            pool->cal, ex, ey, hx, hy);
            FILE *out = samplerate == 12000 ? low : high;
            if (out) {
                for (int i = 0; i < n; i++)
                    fprintf(out, "%.10f %.10f %.10f %.10f\n", ex[i], ey[i], hx[i], hy[i]);
            }
        }
        free(data);
    }

    fclose(in);
    if (high) fclose(high);
    if (low) fclose(low);
    free(high_path); free(low_path); free(rows); free(ex); free(ey); free(hx); free(hy);
}

static void *worker(void *arg) {
    WorkerPool *pool = arg;
    for (;;) {
        pthread_mutex_lock(&pool->mutex);
        if (pool->next_job >= pool->job_count) {
            pthread_mutex_unlock(&pool->mutex);
            break;
        }
        Job *job = &pool->jobs[pool->next_job++];
        pthread_mutex_unlock(&pool->mutex);
        process_file(job, pool);
    }
    return NULL;
}

static void usage(const char *prog) {
    fprintf(stderr,
        "Uso: %s -in=<diretorio> -out=<diretorio> [-seg=4096] [-threads=N] [-nohigh] [-nolow] [arquivo Y...]\n",
        prog);
}

int main(int argc, char **argv) {
    const char *in_dir = NULL;
    const char *out_dir = NULL;
    int segment_size = 4096;
    int thread_count = (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (thread_count < 1) thread_count = 1;
    int no_high = 0, no_low = 0;
    char **explicit = calloc(argc > 0 ? argc : 1, sizeof(char *));
    int explicit_count = 0;

    for (int i = 1; i < argc; i++) {
        if (!strncmp(argv[i], "-in=", 4)) in_dir = argv[i] + 4;
        else if (!strncmp(argv[i], "-out=", 5)) out_dir = argv[i] + 5;
        else if (!strncmp(argv[i], "-seg=", 5)) segment_size = atoi(argv[i] + 5);
        else if (!strncmp(argv[i], "-threads=", 9)) thread_count = atoi(argv[i] + 9);
        else if (!strcmp(argv[i], "-nohigh")) no_high = 1;
        else if (!strcmp(argv[i], "-nolow")) no_low = 1;
        else if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) { usage(argv[0]); return 0; }
        else explicit[explicit_count++] = argv[i];
    }

    if (segment_size < 128) { fprintf(stderr, "Segmentacao minima: 128\n"); return 1; }
    if (thread_count < 1) thread_count = 1;
    if (no_high && no_low) { fprintf(stderr, "Nao pode desativar alto e baixo simultaneamente\n"); return 1; }

    if (!in_dir) in_dir = explicit_count ? NULL : ".";
    if (!out_dir) out_dir = ".";
    if (out_dir && !is_directory(out_dir)) {
        fprintf(stderr, "Diretorio de destino inexistente: %s\n", out_dir);
        return 1;
    }

    Calibration cal[14];
    memset(cal, 0, sizeof(cal));
    int cal_count = 0;
    const char *cal_dir = in_dir ? in_dir : (explicit_count ? dirname(strdup(explicit[0])) : ".");
    if (load_calibrations(cal_dir, cal, &cal_count) != 0) {
        fprintf(stderr, "SENSORS.TBL ou arquivos de calibracao nao encontrados em %s\n", cal_dir);
        return 1;
    }

    Job *jobs = calloc(explicit_count ? explicit_count : 256, sizeof(Job));
    int job_count = 0;

    if (explicit_count) {
        for (int i = 0; i < explicit_count; i++) {
            jobs[job_count].path = explicit[i];
            jobs[job_count].out_dir = (char *)out_dir;
            jobs[job_count].segment_size = segment_size;
            jobs[job_count].no_high = no_high;
            jobs[job_count].no_low = no_low;
            job_count++;
        }
    } else {
        DIR *dir = opendir(in_dir);
        if (!dir) { fprintf(stderr, "Diretorio de entrada inexistente: %s\n", in_dir); return 1; }
        struct dirent *ent;
        while ((ent = readdir(dir))) {
            if (ent->d_name[0] == 'Y') {
                char *path = join_path(in_dir, ent->d_name);
                jobs = realloc(jobs, (job_count + 1) * sizeof(Job));
                jobs[job_count].path = path;
                jobs[job_count].out_dir = (char *)out_dir;
                jobs[job_count].segment_size = segment_size;
                jobs[job_count].no_high = no_high;
                jobs[job_count].no_low = no_low;
                job_count++;
            }
        }
        closedir(dir);
    }

    if (job_count == 0) { fprintf(stderr, "Nenhum arquivo Y encontrado\n"); return 1; }

    WorkerPool pool = {cal, cal_count, PTHREAD_MUTEX_INITIALIZER, jobs, job_count, 0};
    pthread_t *threads = calloc(thread_count, sizeof(pthread_t));
    for (int i = 0; i < thread_count; i++) pthread_create(&threads[i], NULL, worker, &pool);
    for (int i = 0; i < thread_count; i++) pthread_join(threads[i], NULL);

    free(threads); free(explicit); free(jobs);
    for (int i = 0; i < cal_count; i++) free(cal[i].p);
    printf("Fim: %d arquivo(s) processado(s)\n", job_count);
    return 0;
}
