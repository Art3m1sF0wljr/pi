#include <stdio.h>
#include <math.h>
#include <gmp.h>
#include <time.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

// Global precision setting
mp_bitcnt_t prec;

// Function prototypes
void reset();
double seconds();
void writeResultToFile(mpz_t pi, const char* cpuid, mp_bitcnt_t digits);
void writeInfoToFile(mp_bitcnt_t digits, const char* cpuid, double time);
void pi_chudnovsky_bs(mp_bitcnt_t digits, const char* cpuid);
void bs(unsigned long a_i, unsigned long b_i, mpz_t C3_OVER_24, mpz_t* Pab, mpz_t* Qab, mpz_t* Tab);

int main(int argc, char *argv[]) {
    if (argc < 3) {
        printf("Usage: %s <digits> <cpu_id>\n", argv[0]);
        printf("Example: %s 1000 my_cpu\n", argv[0]);
        return 1;
    }

    mp_bitcnt_t digits = atoi(argv[1]);
    const char* cpuid = argv[2];

    // Set precision (approximately 3.32 bits per decimal digit)
    prec = (mp_bitcnt_t)(digits * 3.321928) + 64;

    printf("Calculating PI to %lu digits...\n", digits);
    pi_chudnovsky_bs(digits, cpuid);

    return 0;
}

void reset() {
    // Reset any necessary state (placeholder)
}

double seconds() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec / 1e9;
}

void writeResultToFile(mpz_t pi, const char* cpuid, mp_bitcnt_t digits) {
    char filename[256];
    snprintf(filename, sizeof(filename), "pi_result_%s_%lu.txt", cpuid, digits);
    
    FILE *file = fopen(filename, "w");
    if (!file) {
        perror("Failed to open result file");
        return;
    }

    printf("Writing result to %s...\n", filename);
    mpz_out_str(file, 10, pi);
    fclose(file);
}

void writeInfoToFile(mp_bitcnt_t digits, const char* cpuid, double time) {
    char filename[256];
    snprintf(filename, sizeof(filename), "pi_info_%s_%lu.txt", cpuid, digits);
    
    FILE *file = fopen(filename, "w");
    if (!file) {
        perror("Failed to open info file");
        return;
    }

    fprintf(file, "Calculation of PI to %lu digits\n", digits);
    fprintf(file, "CPU ID: %s\n", cpuid);
    fprintf(file, "Calculation time: %.3f seconds\n", time);
    fprintf(file, "Precision: %lu bits\n", prec);
    fclose(file);
}

void pi_chudnovsky_bs(mp_bitcnt_t digits, const char* cpuid) {
    reset();
    double start = seconds();

    mpf_set_default_prec(prec);

    int64_t C3 = 262537412640768000LL;

    printf("Computing DIGITS_PER_TERM: ");
    mpz_t C3_OVER_24_p;
    mpz_init_set_str(C3_OVER_24_p, "10939058860032000", 10);
    double DIGITS_PER_TERM = log10((double)151931373056000);
    double end = seconds();
    printf("%.3f seconds\n", end - start);

    printf("Computing Binary Splitting parameters: ");
    unsigned long N = (digits / DIGITS_PER_TERM) + 1;
    end = seconds();
    printf("%.3f seconds\n", end - start);

    printf("Computing Binary Splitting terms: ");
    mpz_t Pab, Qab, Tab;
    mpz_init(Pab);
    mpz_init(Qab);
    mpz_init(Tab);

    bs(0, N, C3_OVER_24_p, &Pab, &Qab, &Tab);
    end = seconds();
    printf("%.3f seconds\n", end - start);

    printf("Computing squaring: ");
    mpz_t one_squared;
    mpz_init_set_ui(one_squared, 10);
    mpz_pow_ui(one_squared, one_squared, (2 * digits));
    end = seconds();
    printf("%.3f seconds\n", end - start);

    printf("Computing square root: ");
    mpz_t sqrtC;
    mpz_init(sqrtC);
    mpz_mul_ui(sqrtC, one_squared, 10005);
    mpz_sqrt(sqrtC, sqrtC);
    end = seconds();
    printf("%.3f seconds\n", end - start);

    printf("Computing PI: ");
    mpz_t pi;
    mpz_init(pi);
    mpz_mul_ui(pi, Qab, 426880);
    mpz_mul(pi, pi, sqrtC);
    mpz_div(pi, pi, Tab);
    end = seconds();
    printf("Completed in: %.3f seconds\n", end - start);

    // Clean up
    mpz_clear(Pab);
    mpz_clear(Qab);
    mpz_clear(Tab);
    mpz_clear(one_squared);
    mpz_clear(sqrtC);
    mpz_clear(C3_OVER_24_p);

    writeResultToFile(pi, cpuid, digits);
    writeInfoToFile(digits, cpuid, end - start);
    mpz_clear(pi);
}

void bs(unsigned long a_i, unsigned long b_i, mpz_t C3_OVER_24,
        mpz_t* Pab, mpz_t* Qab, mpz_t* Tab) {
    mpf_set_default_prec(prec);

    mpz_t a, b;
    mpz_init_set_ui(a, a_i);
    mpz_init_set_ui(b, b_i);

    if ((b_i - a_i) == 1) {
        if (a_i == 0) {
            mpz_set_ui(*Pab, 1);
            mpz_set_ui(*Qab, 1);
        } else {
            mpz_t p1, p2, p3;
            mpz_init(p1);
            mpz_mul_ui(p1, a, 6);
            mpz_sub_ui(p1, p1, 5);

            mpz_init(p2);
            mpz_mul_ui(p2, a, 2);
            mpz_sub_ui(p2, p2, 1);

            mpz_init(p3);
            mpz_mul_ui(p3, a, 6);
            mpz_sub_ui(p3, p3, 1);

            mpz_mul(*Pab, p1, p2);
            mpz_mul(*Pab, *Pab, p3);

            mpz_clear(p1);
            mpz_clear(p2);
            mpz_clear(p3);

            mpz_t a3;
            mpz_init(a3);
            mpz_pow_ui(a3, a, 3);
            mpz_mul(*Qab, a3, C3_OVER_24);
            mpz_clear(a3);
        }

        mpz_t t1;
        mpz_init(t1);
        mpz_mul_ui(t1, a, 545140134);
        mpz_add_ui(t1, t1, 13591409);
        mpz_mul(*Tab, *Pab, t1);
        mpz_clear(t1);

        if (a_i & 1)
            mpz_neg(*Tab, *Tab);
    } else {
        unsigned long m = (a_i + b_i) / 2;

        mpz_t Pam, Qam, Tam;
        mpz_init(Pam);
        mpz_init(Qam);
        mpz_init(Tam);
        bs(a_i, m, C3_OVER_24, &Pam, &Qam, &Tam);

        mpz_t Pmb, Qmb, Tmb;
        mpz_init(Pmb);
        mpz_init(Qmb);
        mpz_init(Tmb);
        bs(m, b_i, C3_OVER_24, &Pmb, &Qmb, &Tmb);

        mpz_mul(*Pab, Pam, Pmb);
        mpz_mul(*Qab, Qam, Qmb);

        mpz_t T1, T2;
        mpz_init(T1);
        mpz_init(T2);
        mpz_mul(T1, Qmb, Tam);
        mpz_mul(T2, Pam, Tmb);
        mpz_add(*Tab, T1, T2);

        mpz_clear(Pam);
        mpz_clear(Pmb);
        mpz_clear(Qam);
        mpz_clear(Qmb);
        mpz_clear(Tam);
        mpz_clear(Tmb);
        mpz_clear(T1);
        mpz_clear(T2);
    }

    mpz_clear(a);
    mpz_clear(b);
}
