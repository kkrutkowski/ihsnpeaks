/* Regression tests for .dat inspection and parsing (2-column, 3-column, comments, EOF).
 *
 * Build/run via tests/verify_dat_readout.sh.
 */
#define DEFAULT_MEASUREMENT_SIZE 24

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "metadata.h"
#include "utils/readout.h"

static int failures;

static void check_true(const char *label, bool cond) {
    if (!cond) {
        fprintf(stderr, "FAIL %s\n", label);
        ++failures;
    }
}

static void check_close(const char *label, double got, double want, double tol) {
    double diff = fabs(got - want);
    if (!(diff <= tol)) {
        fprintf(stderr, "FAIL %s: got %.9g want %.9g (|diff|=%.3g > %.3g)\n", label, got, want, diff, tol);
        ++failures;
    }
}

static void write_temp_file(const char *path, const char *content) {
    FILE *fp = fopen(path, "wb");
    if (!fp) {
        perror("fopen");
        exit(EXIT_FAILURE);
    }
    size_t len = strlen(content);
    if (len > 0 && fwrite(content, 1, len, fp) != len) {
        perror("fwrite");
        exit(EXIT_FAILURE);
    }
    fclose(fp);
}

static void load_via_inspect_and_read(const char *path, uint32_t *inspected_count, double *inspected_span, buffer_t *buf) {
    memset(buf, 0, sizeof(*buf));
    *inspected_count = 0;
    *inspected_span = 0.0;

    inspect_dat_file(path, inspected_count, inspected_span);

    FILE *fp = fopen(path, "rb");
    check_true("fopen for size", fp != NULL);
    if (!fp) return;
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fclose(fp);

    uint32_t cap = *inspected_count > 0 ? *inspected_count : 1U;
    buf->len = cap;
    buf->x = calloc(cap, sizeof(double));
    buf->y = calloc(cap, sizeof(float));
    buf->dy = calloc(cap, sizeof(float));
    buf->readBuf = calloc((size_t)(sz > 0 ? sz : 0) + 1U, 1);
    check_true("alloc test buffers", buf->x && buf->y && buf->dy && buf->readBuf);
    if (!buf->x || !buf->y || !buf->dy || !buf->readBuf) return;

    read_dat(path, buf);
}

static void free_test_buf(buffer_t *buf) {
    free(buf->x);
    free(buf->y);
    free(buf->dy);
    free(buf->readBuf);
    memset(buf, 0, sizeof(*buf));
}

static void test_two_column_dat(const char *dir) {
    char path[512];
    snprintf(path, sizeof(path), "%s/two_col.dat", dir);
    write_temp_file(path,
                    "10.5 18.25\n"
                    "11.5 18.50\n"
                    "12.5 18.75\n"
                    "13.5 19.00\n");

    uint32_t count = 0;
    double span = 0.0;
    buffer_t buf;
    load_via_inspect_and_read(path, &count, &span, &buf);

    check_true("2col inspect count == 4", count == 4U);
    check_close("2col inspect span == 3.0", span, 3.0, 1e-12);
    check_true("2col read n == 4", buf.n == 4U);
    const double exp_x[4] = {10.5, 11.5, 12.5, 13.5};
    const float exp_y[4] = {18.25f, 18.50f, 18.75f, 19.00f};
    for (uint32_t i = 0; i < 4U && i < buf.n; ++i) {
        check_close("2col x", buf.x[i], exp_x[i], 1e-12);
        check_close("2col y", buf.y[i], exp_y[i], 1e-6);
        check_close("2col default dy", buf.dy[i], 1.0, 1e-6);
    }
    free_test_buf(&buf);
}

static void test_two_column_crlf_no_newline_and_comments(const char *dir) {
    char path[512];
    snprintf(path, sizeof(path), "%s/two_col_messy.dat", dir);
    write_temp_file(path,
                    "# HJD  mag\r\n"
                    "  \r\n"
                    "HJD mag\r\n"
                    "1st_col 2nd_col\r\n"
                    "  100.0\t15.125   \r\n"
                    "nan 15.0\r\n"
                    "101.25   15.375  # inline comment\r\n"
                    "102.5 15.625");

    uint32_t count = 0;
    double span = 0.0;
    buffer_t buf;
    load_via_inspect_and_read(path, &count, &span, &buf);

    check_true("2col messy inspect count == 3", count == 3U);
    check_close("2col messy inspect span == 2.5", span, 2.5, 1e-12);
    check_true("2col messy read n == 3", buf.n == 3U);
    const double exp_x[3] = {100.0, 101.25, 102.5};
    const float exp_y[3] = {15.125f, 15.375f, 15.625f};
    for (uint32_t i = 0; i < 3U && i < buf.n; ++i) {
        check_close("2col messy x", buf.x[i], exp_x[i], 1e-12);
        check_close("2col messy y", buf.y[i], exp_y[i], 1e-6);
        check_close("2col messy default dy", buf.dy[i], 1.0, 1e-6);
    }
    free_test_buf(&buf);
}

static void test_single_row_two_column(const char *dir) {
    char path[512];
    snprintf(path, sizeof(path), "%s/single_row.dat", dir);
    write_temp_file(path, "42.0 17.5");

    uint32_t count = 0;
    double span = 0.0;
    buffer_t buf;
    load_via_inspect_and_read(path, &count, &span, &buf);

    check_true("single row inspect count == 1", count == 1U);
    check_close("single row span == 0.0", span, 0.0, 1e-12);
    check_true("single row read n == 1", buf.n == 1U);
    if (buf.n == 1U) {
        check_close("single row x", buf.x[0], 42.0, 1e-12);
        check_close("single row y", buf.y[0], 17.5, 1e-6);
        check_close("single row dy", buf.dy[0], 1.0, 1e-6);
    }
    free_test_buf(&buf);
}

static void test_three_column_and_extra_columns(const char *dir) {
    char path[512];
    snprintf(path, sizeof(path), "%s/three_col.dat", dir);
    write_temp_file(path,
                    "5265.87505 18.231 0.029 A\n"
                    "5266.82131 18.242 -1.0 # negative dy kept for preprocess\n"
                    "5267.84855 18.203 0.025");

    uint32_t count = 0;
    double span = 0.0;
    buffer_t buf;
    load_via_inspect_and_read(path, &count, &span, &buf);

    check_true("3col inspect count == 3", count == 3U);
    check_close("3col inspect span", span, 5267.84855 - 5265.87505, 1e-9);
    check_true("3col read n == 3", buf.n == 3U);
    const double exp_x[3] = {5265.87505, 5266.82131, 5267.84855};
    const float exp_y[3] = {18.231f, 18.242f, 18.203f};
    const float exp_dy[3] = {0.029f, -1.0f, 0.025f};
    for (uint32_t i = 0; i < 3U && i < buf.n; ++i) {
        check_close("3col x", buf.x[i], exp_x[i], 1e-9);
        check_close("3col y", buf.y[i], exp_y[i], 1e-5);
        check_close("3col dy", buf.dy[i], exp_dy[i], 1e-5);
    }
    free_test_buf(&buf);
}

int main(int argc, char **argv) {
    const char *dir = argc > 1 ? argv[1] : "/tmp";
    test_two_column_dat(dir);
    test_two_column_crlf_no_newline_and_comments(dir);
    test_single_row_two_column(dir);
    test_three_column_and_extra_columns(dir);

    if (failures > 0) {
        fprintf(stderr, "%d test(s) failed\n", failures);
        return 1;
    }
    printf("PASS: all dat readout unit checks passed\n");
    return 0;
}
