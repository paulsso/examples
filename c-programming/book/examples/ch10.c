/* ============================================================================
 * ch10.c - self-checking examples for Chapter 10 (File I/O).
 *
 * Every Example and every numbered exercise answer of book/10-file-io.md is
 * printed and checked here. The course's own functions (write_lines_to_file,
 * read_file_lines, append_line_to_file, save_students_binary,
 * load_students_binary, count_words) are exercised by including main.c.
 *
 * Files: the program creates one private directory with mkdtemp() in the
 * system temporary directory ($TMPDIR, else /tmp), writes only there or to
 * tmpfile() streams, and removes everything before it exits. No path, timing
 * or address is printed, so the output is deterministic.
 *
 * POSIX is needed for mkdtemp, fstat, fsync, fork and setrlimit, hence the
 * feature-test macro before any header.
 * ========================================================================== */
#define _POSIX_C_SOURCE 200809L

#define main course_main
#include "../../main.c"
#undef main

#include "book_check.h"

#include <float.h>
#include <signal.h>
#include <stddef.h>
#include <stdint.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

/* ---------------------------------------------------------------------------
 * The private temporary directory and small helpers
 * ------------------------------------------------------------------------- */

static char g_dir[4096];

/* Build "<g_dir>/<name>" into buf. */
static const char *tpath(char *buf, size_t n, const char *name)
{
    snprintf(buf, n, "%s/%s", g_dir, name);
    return buf;
}

/* The kernel's idea of the file size: what has really been written(2). */
static long kernel_size(FILE *f)
{
    struct stat st;
    if (fstat(fileno(f), &st) != 0) return -1;
    return (long)st.st_size;
}

static long path_size(const char *path)
{
    struct stat st;
    if (stat(path, &st) != 0) return -1;
    return (long)st.st_size;
}

/* Write n raw bytes to path (binary, truncating). */
static bool put_file(const char *path, const void *data, size_t n)
{
    FILE *f = fopen(path, "wb");
    if (f == NULL) return false;
    size_t w = fwrite(data, 1, n, f);
    int c = fclose(f);
    return w == n && c == 0;
}

/* Read up to max bytes of path into buf; returns the count, or -1. */
static long get_file(const char *path, void *buf, size_t max)
{
    FILE *f = fopen(path, "rb");
    if (f == NULL) return -1;
    size_t r = fread(buf, 1, max, f);
    fclose(f);
    return (long)r;
}

/* Print a byte string with \n and \r escaped, inside quotes. */
static void print_escaped(const char *s, size_t n)
{
    putchar('"');
    for (size_t i = 0; i < n; i++) {
        if (s[i] == '\n') fputs("\\n", stdout);
        else if (s[i] == '\r') fputs("\\r", stdout);
        else putchar(s[i]);
    }
    putchar('"');
}

static void hex_bytes(const unsigned char *p, size_t n)
{
    for (size_t i = 0; i < n; i++) printf("%s%02x", i ? " " : "", p[i]);
}

/* ===========================================================================
 * 10.1 Streams and the FILE lifecycle
 * ========================================================================= */

static const char *const COURSE_LINES[] = {
    "First line written from C.",
    "Files are streams of bytes.",
    "Always check fopen's return value.",
};
static const char *const APPENDED = "This line was appended.";

static void ex_10_1(void)
{
    example("10.1", "the course's text round trip");
    char path[4200];
    tpath(path, sizeof path, "course_demo.txt");
    bool w = write_lines_to_file(path, COURSE_LINES, ARRAY_LEN(COURSE_LINES));
    bool a = append_line_to_file(path, APPENDED);
    printf("write_lines_to_file: %s, append_line_to_file: %s\n",
           w ? "true" : "false", a ? "true" : "false");
    long n = read_file_lines(path);
    long size = path_size(path);
    printf("read_file_lines returned %ld; file size %ld bytes\n", n, size);

    size_t want = strlen(APPENDED) + 1;
    for (size_t i = 0; i < ARRAY_LEN(COURSE_LINES); i++) want += strlen(COURSE_LINES[i]) + 1;
    CHECK(w && a, "course writers succeed");
    CHECK(n == 4, "four lines read back");
    CHECK(size == (long)want && want == 114, "size is the sum of line lengths plus newlines (%zu)", want);
    remove(path);
}

static void ex_10_2(void)
{
    example("10.2", "text and binary mode read the same bytes on POSIX");
    char path[4200];
    tpath(path, sizeof path, "crlf.txt");
    const char data[] = "a\r\nb\n";
    put_file(path, data, 5);
    const char *modes[] = { "r", "rb" };
    int counts[2] = { 0, 0 };
    for (int m = 0; m < 2; m++) {
        FILE *f = fopen(path, modes[m]);
        if (f == NULL) { CHECK(0, "open"); return; }
        unsigned char got[16];
        int c, k = 0;
        while ((c = fgetc(f)) != EOF && k < 16) got[k++] = (unsigned char)c;
        fclose(f);
        counts[m] = k;
        printf("mode %-3s reads %d bytes: ", modes[m], k);
        hex_bytes(got, (size_t)k);
        printf("\n");
        CHECK(k == 5 && memcmp(got, data, 5) == 0, "mode %s returns the bytes unchanged", modes[m]);
    }
    CHECK(counts[0] == counts[1], "no newline translation on POSIX");
    remove(path);
}

static void ex_10_3(void)
{
    example("10.3", "the standard streams and stdio's limits");
    printf("fileno: stdin %d, stdout %d, stderr %d\n", fileno(stdin), fileno(stdout), fileno(stderr));
    printf("EOF = %d, BUFSIZ = %d, FOPEN_MAX = %d, FILENAME_MAX = %d\n",
           EOF, BUFSIZ, FOPEN_MAX, FILENAME_MAX);
    CHECK(fileno(stdin) == STDIN_FILENO && fileno(stdout) == STDOUT_FILENO &&
          fileno(stderr) == STDERR_FILENO && STDERR_FILENO == 2, "descriptors 0, 1, 2");
    CHECK(EOF < 0, "EOF is negative (7.21.1)");
    CHECK(BUFSIZ >= 256 && BUFSIZ == 8192, "BUFSIZ >= 256; glibc 8192");
    CHECK(FOPEN_MAX >= 8 && FOPEN_MAX == 16, "FOPEN_MAX >= 8; glibc 16");
    CHECK(FILENAME_MAX == 4096, "glibc FILENAME_MAX");
}

/* Reset path to "old\n", open it with mode, try to write "NEW", report. */
static void try_mode(const char *path, const char *mode, const char *expect, size_t expect_len)
{
    put_file(path, "old\n", 4);
    FILE *f = fopen(path, mode);
    char buf[32];
    if (f == NULL) {
        int e = errno;
        printf("%-4s fopen failed: %s\n", mode, strerror(e));
        CHECK(expect == NULL && e == EEXIST, "%s fails with EEXIST", mode);
        return;
    }
    bool writable = strchr(mode, 'w') || strchr(mode, 'a') || strchr(mode, '+');
    if (strchr(mode, 'a')) fseek(f, 0, SEEK_SET);   /* append ignores this */
    if (writable) fputs("NEW", f);
    fclose(f);
    long n = get_file(path, buf, sizeof buf);
    printf("%-4s %-9s ", mode, writable ? "wrote NEW" : "read-only");
    print_escaped(buf, (size_t)n);
    printf("\n");
    CHECK(n == (long)expect_len && memcmp(buf, expect, expect_len) == 0, "mode %s result", mode);
}

static void ex_10_4(void)
{
    example("10.4", "what each mode does to an existing file");
    char path[4200];
    tpath(path, sizeof path, "modes.txt");
    printf("each run starts from a file holding \"old\\n\"\n");
    try_mode(path, "r", "old\n", 4);
    try_mode(path, "w", "NEW", 3);
    try_mode(path, "a", "old\nNEW", 7);
    try_mode(path, "r+", "NEW\n", 4);
    try_mode(path, "w+", "NEW", 3);
    try_mode(path, "a+", "old\nNEW", 7);
    try_mode(path, "wx", NULL, 0);
    remove(path);
}

static void ex_10_5(void)
{
    example("10.5", "why fopen failed: errno and strerror");
    char path[4200];
    tpath(path, sizeof path, "no-such-file.txt");
    errno = 0;
    FILE *f = fopen(path, "r");
    int e1 = errno;
    printf("fopen(missing, \"r\")   -> %s, errno %s: %s\n", f ? "FILE *" : "NULL",
           e1 == ENOENT ? "ENOENT" : "?", strerror(e1));
    CHECK(f == NULL && e1 == ENOENT, "missing file gives ENOENT");
    if (f) fclose(f);

    errno = 0;
    f = fopen(g_dir, "w");
    int e2 = errno;
    printf("fopen(directory, \"w\") -> %s, errno %s: %s\n", f ? "FILE *" : "NULL",
           e2 == EISDIR ? "EISDIR" : "?", strerror(e2));
    CHECK(f == NULL && e2 == EISDIR, "writing a directory gives EISDIR");
    if (f) fclose(f);

    /* The course's reader reports the same failure (on stderr) and returns -1. */
    long n = read_file_lines(path);
    printf("read_file_lines(missing) returned %ld\n", n);
    CHECK(n == -1, "course reader returns -1");
}

static void ex_10_6(void)
{
    example("10.6", "tmpfile and mkstemp");
    FILE *t = tmpfile();
    if (t == NULL) { CHECK(0, "tmpfile"); return; }
    fprintf(t, "%d %d %d\n", 10, 20, 12);
    rewind(t);
    int a, b, c;
    int got = fscanf(t, "%d %d %d", &a, &b, &c);
    fclose(t);                        /* tmpfile's file is removed here */
    printf("tmpfile: wrote and reread 3 numbers, sum %d\n", a + b + c);
    CHECK(got == 3 && a + b + c == 42, "tmpfile round trip");

    char tmpl[4200];
    snprintf(tmpl, sizeof tmpl, "%s/data-XXXXXX", g_dir);
    size_t before = strlen(tmpl);
    int fd = mkstemp(tmpl);
    if (fd < 0) { CHECK(0, "mkstemp"); return; }
    size_t changed = 0;
    for (size_t i = before - 6; i < before; i++) changed += tmpl[i] != 'X';
    FILE *f = fdopen(fd, "w+");
    long sz = kernel_size(f);
    printf("mkstemp: name keeps its length (%s), file exists, size %ld\n",
           strlen(tmpl) == before ? "yes" : "no", sz);
    CHECK(strlen(tmpl) == before && sz == 0, "mkstemp created an empty file");
    CHECK(changed >= 1, "the XXXXXX suffix was replaced (%zu of 6 differ from X)", changed);
    fclose(f);                         /* closes fd too */
    CHECK(remove(tmpl) == 0, "mkstemp's file must be removed by hand");
}

static void ex_10_7(void)
{
    example("10.7", "the data reaches the file at fclose");
    char path[4200];
    tpath(path, sizeof path, "close.txt");
    FILE *f = fopen(path, "w");
    if (f == NULL) { CHECK(0, "open"); return; }
    int total = 0;
    for (size_t i = 0; i < ARRAY_LEN(COURSE_LINES); i++) total += fprintf(f, "%s\n", COURSE_LINES[i]);
    long before = path_size(path);
    int rc = fclose(f);
    long after = path_size(path);
    printf("fprintf returned %d bytes in all; on disk before fclose: %ld, fclose returned %d, after: %ld\n",
           total, before, rc, after);
    CHECK(total == 90 && before == 0 && rc == 0 && after == 90, "fclose flushes the buffer");
    remove(path);
}

/* Copy src to dst. One exit path releases everything (goto cleanup). */
static int copy_file(const char *src, const char *dst, long *copied)
{
    int status = -1;
    FILE *in = NULL, *out = NULL;
    char buf[4096];
    long total = 0;

    in = fopen(src, "rb");
    if (in == NULL) goto cleanup;
    out = fopen(dst, "wb");
    if (out == NULL) goto cleanup;

    size_t n;
    while ((n = fread(buf, 1, sizeof buf, in)) > 0) {
        if (fwrite(buf, 1, n, out) != n) goto cleanup;
        total += (long)n;
    }
    if (ferror(in)) goto cleanup;
    status = 0;

cleanup:
    if (in != NULL) fclose(in);
    if (out != NULL && fclose(out) != 0) status = -1;
    *copied = total;
    return status;
}

static void ex_10_8(void)
{
    example("10.8", "copy_file with a single cleanup path");
    char src[4200], dst[4200], missing[4200];
    tpath(src, sizeof src, "src.bin");
    tpath(dst, sizeof dst, "dst.bin");
    tpath(missing, sizeof missing, "missing.bin");
    static unsigned char data[10000];
    for (size_t i = 0; i < sizeof data; i++) data[i] = (unsigned char)(i * 7 + 3);
    put_file(src, data, sizeof data);
    long copied = 0;
    int rc = copy_file(src, dst, &copied);
    static unsigned char back[12000];
    long n = get_file(dst, back, sizeof back);
    printf("copy_file(src, dst) = %d, copied %ld bytes, identical: %s\n", rc, copied,
           n == (long)sizeof data && memcmp(back, data, sizeof data) == 0 ? "yes" : "no");
    CHECK(rc == 0 && copied == 10000 && n == 10000 && memcmp(back, data, sizeof data) == 0, "copy is exact");
    int rc2 = copy_file(missing, dst, &copied);
    printf("copy_file(missing, dst) = %d, copied %ld bytes\n", rc2, copied);
    CHECK(rc2 == -1 && copied == 0, "missing source fails cleanly");
    remove(src);
    remove(dst);
}

/* ===========================================================================
 * 10.2 Text I/O
 * ========================================================================= */

static void ex_10_9(void)
{
    example("10.9", "why fgetc returns int");
    char path[4200];
    tpath(path, sizeof path, "ff.bin");
    const unsigned char data[] = { 'a', 'b', 0xFF, 'c', 'd' };
    put_file(path, data, sizeof data);

    FILE *f = fopen(path, "rb");
    int c, with_int = 0;
    while ((c = fgetc(f)) != EOF) with_int++;
    fclose(f);

    f = fopen(path, "rb");
    char ch;
    int with_char = 0;
    while ((ch = (char)fgetc(f)) != EOF) with_char++;   /* the classic bug */
    fclose(f);
    printf("int c : %d bytes counted\nchar c: %d bytes counted (char is %s here)\n",
           with_int, with_char, CHAR_MIN < 0 ? "signed" : "unsigned");
    CHECK(with_int == 5, "int loop sees all 5 bytes");
    CHECK(CHAR_MIN < 0 && with_char == 2, "signed char: 0xFF becomes -1 == EOF, loop stops at 2");
    remove(path);
}

static void ex_10_10(void)
{
    example("10.10", "fgets with a small buffer");
    FILE *f = tmpfile();
    fputs("Files are streams of bytes.\nOK\n", f);
    rewind(f);
    char buf[8];
    int calls = 0, complete = 0;
    while (fgets(buf, sizeof buf, f) != NULL) {
        calls++;
        size_t len = strlen(buf);
        bool whole = len > 0 && buf[len - 1] == '\n';
        complete += whole;
        printf("call %d: ", calls);
        print_escaped(buf, len);
        printf("%s\n", whole ? "  <- ends a line" : "");
    }
    fclose(f);
    CHECK(calls == 5 && complete == 2, "28-char line needs 4 calls with n = 8, plus 1 for OK");

    /* The strcspn idiom from read_file_lines. */
    char line[] = "no newline";
    char line2[] = "with newline\n";
    line[strcspn(line, "\n")] = '\0';
    line2[strcspn(line2, "\n")] = '\0';
    printf("strcspn strip: \"%s\" (%zu), \"%s\" (%zu)\n", line, strlen(line), line2, strlen(line2));
    CHECK(strlen(line) == 10 && strlen(line2) == 12, "strcspn strip is safe with or without newline");
}

/* Read one line of any length. Returns a malloc'd string without the '\n'
 * (caller frees), or NULL at end of file. *grows counts reallocations. */
static char *read_line(FILE *f, int *grows)
{
    size_t cap = 16, len = 0;
    char *s = malloc(cap);
    if (s == NULL) return NULL;
    int c;
    while ((c = fgetc(f)) != EOF && c != '\n') {
        if (len + 1 == cap) {
            char *t = realloc(s, cap * 2);
            if (t == NULL) { free(s); return NULL; }
            s = t;
            cap *= 2;
            (*grows)++;
        }
        s[len++] = (char)c;
    }
    if (c == EOF && len == 0) { free(s); return NULL; }
    s[len] = '\0';
    return s;
}

static void ex_10_11(void)
{
    example("10.11", "a line of any length");
    FILE *f = tmpfile();
    for (int i = 0; i < 1000; i++) fputc('a' + i % 26, f);
    fputs("\nshort\n", f);
    rewind(f);
    int grows = 0, n = 0;
    size_t lens[4];
    char *s;
    while ((s = read_line(f, &grows)) != NULL) {
        if (n < 4) lens[n] = strlen(s);
        n++;
        free(s);
    }
    fclose(f);
    printf("lines %d, lengths %zu and %zu, reallocations %d\n", n, lens[0], lens[1], grows);
    CHECK(n == 2 && lens[0] == 1000 && lens[1] == 5, "line lengths");
    CHECK(grows == 6, "16 -> 1024 is 6 doublings (1024 = 16 * 2^6)");
}

static void ex_10_12(void)
{
    example("10.12", "fprintf returns the bytes it produced");
    FILE *f = tmpfile();
    int n = fprintf(f, "%s,%d,%.2f\n", "Alice", 1001, 3.85);
    int m = snprintf(NULL, 0, "%s,%d,%.2f\n", "Alice", 1001, 3.85);
    long pos = ftell(f);
    fclose(f);
    printf("fprintf returned %d, snprintf(NULL, 0, ...) says %d, ftell says %ld\n", n, m, pos);
    CHECK(n == 16 && m == 16 && pos == 16, "Alice,1001,3.85\\n is 16 bytes");
}

static void ex_10_13(void)
{
    example("10.13", "fscanf counts conversions");
    FILE *f = tmpfile();
    fputs("Alice 1001 3.85\nBob x 3.42\nCarol 1003 3.90\n", f);
    rewind(f);
    char name[32];
    int id;
    double gpa;
    int r1 = fscanf(f, "%31s %d %lf", name, &id, &gpa);
    printf("call 1 returned %d: %s %d %.2f\n", r1, name, id, gpa);
    int r2 = fscanf(f, "%31s %d %lf", name, &id, &gpa);
    int next = fgetc(f);
    printf("call 2 returned %d: name \"%s\", then stopped; next unread char '%c'\n", r2, name, next);
    ungetc(next, f);
    int r3 = fscanf(f, "%31s %d %lf", name, &id, &gpa);
    printf("call 3 returned %d: name \"%s\", id %d, gpa %.2f  (out of step)\n", r3, name, id, gpa);
    fclose(f);
    CHECK(r1 == 3 && id != 0, "first record parses");
    CHECK(r2 == 1 && next == 'x', "second stops at x");
    CHECK(r3 == 3 && strcmp(name, "x") == 0 && id == 3 && fabs(gpa - 0.42) < 1e-12, "third desynchronised");
}

enum parse_status { P_OK, P_FIELDS, P_ID_SYNTAX, P_ID_RANGE, P_GPA_SYNTAX };
static const char *const P_NAMES[] = { "ok", "missing field", "id not a number", "id out of range",
                                       "gpa not a number" };

static enum parse_status parse_student(char *line, Student *s)
{
    char *name = strtok(line, " \n");
    char *id_s = strtok(NULL, " \n");
    char *gpa_s = strtok(NULL, " \n");
    if (name == NULL || id_s == NULL || gpa_s == NULL) return P_FIELDS;

    char *end;
    errno = 0;
    long id = strtol(id_s, &end, 10);
    if (end == id_s || *end != '\0') return P_ID_SYNTAX;
    if (errno == ERANGE || id < 0 || id > INT_MAX) return P_ID_RANGE;

    errno = 0;
    double gpa = strtod(gpa_s, &end);
    if (end == gpa_s || *end != '\0' || errno == ERANGE) return P_GPA_SYNTAX;

    memset(s, 0, sizeof *s);
    snprintf(s->name, sizeof s->name, "%s", name);
    s->id = (int)id;
    s->gpa = gpa;
    return P_OK;
}

static void ex_10_14(void)
{
    example("10.14", "fgets, strtol and strtod");
    FILE *f = tmpfile();
    fputs("Alice 1001 3.85\nBob x 3.42\nCarol 99999999999999999999 3.90\n"
          "Dave 1004 3.7abc\nEve 1005\nFrank 1006 3.60\n", f);
    rewind(f);
    char line[128];
    int lineno = 0, ok = 0;
    enum parse_status got[8];
    while (fgets(line, sizeof line, f) != NULL && lineno < 8) {
        Student s;
        enum parse_status st = parse_student(line, &s);
        got[lineno++] = st;
        printf("line %d: %s", lineno, P_NAMES[st]);
        if (st == P_OK) { ok++; printf(" -> "); student_print(&s); } else printf("\n");
    }
    fclose(f);
    CHECK(lineno == 6 && ok == 2, "two of six lines valid");
    CHECK(got[1] == P_ID_SYNTAX && got[2] == P_ID_RANGE && got[3] == P_GPA_SYNTAX && got[4] == P_FIELDS,
          "each bad line gets its own diagnosis");
}

static void ex_10_15(void)
{
    example("10.15", "the while (!feof(f)) bug");
    FILE *f = tmpfile();
    fputs("one\ntwo\nthree\n", f);
    rewind(f);
    char buf[32] = "";
    int wrong = 0;
    printf("wrong loop:");
    while (!feof(f)) {
        char *ignored = fgets(buf, sizeof buf, f);   /* result unchecked: the bug */
        (void)ignored;
        buf[strcspn(buf, "\n")] = '\0';
        printf(" [%s]", buf);
        wrong++;
    }
    printf("  -> %d iterations\n", wrong);
    rewind(f);
    int right = 0;
    printf("right loop:");
    while (fgets(buf, sizeof buf, f) != NULL) {
        buf[strcspn(buf, "\n")] = '\0';
        printf(" [%s]", buf);
        right++;
    }
    printf("  -> %d iterations\n", right);
    fclose(f);
    CHECK(wrong == 4 && right == 3, "feof loop runs once too often");
}

static void ex_10_16(void)
{
    example("10.16", "end of file or error?");
    FILE *f = tmpfile();
    fputs("0123456789", f);
    rewind(f);
    char buf[100];
    size_t n = fread(buf, 1, sizeof buf, f);
    printf("fread(100) on a 10-byte file: returned %zu, feof %d, ferror %d\n",
           n, feof(f) != 0, ferror(f) != 0);
    CHECK(n == 10 && feof(f) && !ferror(f), "short count at end of file is not an error");
    fclose(f);

    char path[4200];
    tpath(path, sizeof path, "wonly.txt");
    f = fopen(path, "w");
    errno = 0;
    int c = fgetc(f);
    int e = errno;
    printf("fgetc on a \"w\" stream: returned %s, feof %d, ferror %d, errno %s\n",
           c == EOF ? "EOF" : "?", feof(f) != 0, ferror(f) != 0, e == EBADF ? "EBADF" : "?");
    CHECK(c == EOF && !feof(f) && ferror(f) && e == EBADF, "reading a write-only stream is an error");
    clearerr(f);
    printf("after clearerr: ferror %d\n", ferror(f) != 0);
    CHECK(!ferror(f), "clearerr resets the error indicator");
    fclose(f);
    remove(path);
}

static void ex_10_17(void)
{
    example("10.17", "end-of-file is sticky");
    char path[4200];
    tpath(path, sizeof path, "log.txt");
    put_file(path, "first\n", 6);
    FILE *r = fopen(path, "r");
    char buf[32];
    int lines = 0;
    while (fgets(buf, sizeof buf, r) != NULL) lines++;
    FILE *w = fopen(path, "a");
    fputs("second\n", w);
    fclose(w);                               /* "second" is now in the file */
    char *again = fgets(buf, sizeof buf, r);
    printf("read %d line; another writer appends; fgets now returns %s\n", lines,
           again ? "a line" : "NULL (EOF indicator still set)");
    clearerr(r);
    again = fgets(buf, sizeof buf, r);
    buf[strcspn(buf, "\n")] = '\0';
    printf("after clearerr: \"%s\"\n", again ? buf : "(none)");
    fclose(r);
    CHECK(lines == 1, "one line before the append");
    CHECK(again != NULL && strcmp(buf, "second") == 0, "clearerr lets the reader continue (tail -f)");
    remove(path);
}

/* ===========================================================================
 * 10.3 Buffering and the path to the disk
 * ========================================================================= */

/* Write total bytes one fputc at a time (newline every 20th) under the
 * given buffering mode; count how often the kernel's file size changed. */
static int count_writes(int mode, size_t bufsize, int total, long *first_seen)
{
    FILE *f = tmpfile();
    static char buf[4096];
    setvbuf(f, mode == _IONBF ? NULL : buf, mode, bufsize);
    long last = 0;
    int writes = 0;
    *first_seen = -1;
    for (int i = 0; i < total; i++) {
        fputc(i % 20 == 19 ? '\n' : 'x', f);
        long now = kernel_size(f);
        if (now != last) {
            writes++;
            if (*first_seen < 0) *first_seen = now;
            last = now;
        }
    }
    fflush(f);
    if (kernel_size(f) != last) writes++;
    fclose(f);
    return writes;
}

static void ex_10_18(void)
{
    example("10.18", "full, line and no buffering");
    long first;
    int full = count_writes(_IOFBF, 64, 200, &first);
    printf("_IOFBF, 64-byte buffer: %3d writes (first after %ld bytes)\n", full, first);
    CHECK(full == 4 && first == 64, "200 bytes = 3 full buffers + remainder at the end");
    int line = count_writes(_IOLBF, 64, 200, &first);
    printf("_IOLBF, 64-byte buffer: %3d writes (first after %ld bytes)\n", line, first);
    CHECK(line == 10 && first == 20, "one write per 20-byte line");
    int none = count_writes(_IONBF, 0, 200, &first);
    printf("_IONBF               : %3d writes (first after %ld bytes)\n", none, first);
    CHECK(none == 200 && first == 1, "one write per byte");
}

/* Child process writes to path, then ends with exit() or _Exit(). */
static long child_writes(const char *path, bool use_exit)
{
    fflush(stdout);                 /* or the child would print our buffer too */
    pid_t pid = fork();
    if (pid == 0) {
        FILE *f = fopen(path, "w");
        if (f != NULL) fputs("results of a long computation\n", f);
        if (use_exit) exit(0);       /* closes all streams (7.22.4.4) */
        _Exit(0);                    /* need not flush (7.22.4.5) */
    }
    int status;
    waitpid(pid, &status, 0);
    return path_size(path);
}

static void ex_10_19(void)
{
    example("10.19", "a crash loses the buffer");
    char path[4200];
    tpath(path, sizeof path, "results.txt");
    long a = child_writes(path, true);
    printf("child ends with exit(0):  file holds %ld bytes\n", a);
    long b = child_writes(path, false);
    printf("child ends with _Exit(0): file holds %ld bytes\n", b);
    CHECK(a == 30 && b == 0, "exit flushes, _Exit (like a crash) does not");
    remove(path);
}

static void ex_10_20(void)
{
    example("10.20", "flushing every line against once");
    const int lines = 100000;
    int results[2];
    for (int per_line = 1; per_line >= 0; per_line--) {
        FILE *f = tmpfile();
        static char buf[4096];
        setvbuf(f, buf, _IOFBF, sizeof buf);
        long last = 0;
        int writes = 0;
        for (int i = 0; i < lines; i++) {
            fprintf(f, "line %05d\n", i);
            if (per_line) fflush(f);
            long now = kernel_size(f);
            if (now != last) { writes++; last = now; }
        }
        fflush(f);
        long size = kernel_size(f);
        if (size != last) writes++;
        fclose(f);
        results[per_line] = writes;
        printf("%-16s %7d write(2) calls for %ld bytes\n",
               per_line ? "fflush per line:" : "fflush at end:", writes, size);
        CHECK(size == 1100000, "100000 lines of 11 bytes");
    }
    long want = (1100000 + 4095) / 4096;
    CHECK(results[1] == 100000, "one write per line");
    CHECK(results[0] == want && want == 269, "ceil(1100000 / 4096) = 269 writes");
}

static void ex_10_21(void)
{
    example("10.21", "an error that surfaces only at fclose");
    char path[4200];
    tpath(path, sizeof path, "limited.bin");
    FILE *f = fopen(path, "wb");
    if (f == NULL) { CHECK(0, "open"); return; }
    char data[150];
    memset(data, 'z', sizeof data);

    fflush(stdout);
    void (*old_handler)(int) = signal(SIGXFSZ, SIG_IGN);   /* or the kernel kills us */
    struct rlimit old, low;
    getrlimit(RLIMIT_FSIZE, &old);
    low = old;
    low.rlim_cur = 100;
    setrlimit(RLIMIT_FSIZE, &low);                          /* files may hold 100 bytes */

    size_t w = fwrite(data, 1, sizeof data, f);
    errno = 0;
    int rc = fclose(f);
    int e = errno;

    setrlimit(RLIMIT_FSIZE, &old);
    signal(SIGXFSZ, old_handler);

    long size = path_size(path);
    printf("fwrite returned %zu (all of it); fclose returned %d, errno %s: %s\n",
           w, rc, e == EFBIG ? "EFBIG" : "?", strerror(e));
    printf("the file holds %ld of the 150 bytes\n", size);
    CHECK(w == 150 && rc == EOF && e == EFBIG && size == 100, "only fclose reports the failure");
    remove(path);
}

/* Replace path's content atomically: write a temporary file in the same
 * directory, flush it to the kernel, fsync it to the disk, then rename. */
static bool save_atomically(const char *path, const char *text)
{
    char tmp[4300];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (f == NULL) return false;
    bool ok = fputs(text, f) != EOF;
    ok = fflush(f) == 0 && ok;                 /* stdio buffer -> kernel   */
    ok = fsync(fileno(f)) == 0 && ok;          /* kernel cache -> disk     */
    ok = fclose(f) == 0 && ok;
    if (!ok) { remove(tmp); return false; }
    return rename(tmp, path) == 0;             /* atomic on POSIX           */
}

static void ex_10_22(void)
{
    example("10.22", "save, fsync, rename");
    char path[4200], tmp[4300], buf[64];
    tpath(path, sizeof path, "settings.txt");
    put_file(path, "version 1\n", 10);
    bool ok = save_atomically(path, "version 2\n");
    long n = get_file(path, buf, sizeof buf);
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *t = fopen(tmp, "r");
    printf("save_atomically: %s; file now ", ok ? "true" : "false");
    print_escaped(buf, (size_t)n);
    printf("; temporary left behind: %s\n", t ? "yes" : "no");
    CHECK(ok && n == 10 && memcmp(buf, "version 2\n", 10) == 0 && t == NULL, "atomic replace");
    if (t) fclose(t);
    remove(path);
}

static void ex_10_23(void)
{
    example("10.23", "random access and an in-place update");
    FILE *f = tmpfile();                       /* opened "wb+" */
    for (int32_t i = 0; i < 100; i++) {
        int32_t sq = i * i;
        fwrite(&sq, sizeof sq, 1, f);
    }
    long size = ftell(f);
    fseek(f, 37 * (long)sizeof(int32_t), SEEK_SET);
    int32_t v;
    size_t r1 = fread(&v, sizeof v, 1, f);
    long pos = ftell(f);
    printf("file %ld bytes; record 37 = %d, position after reading it %ld\n", size, (int)v, pos);
    /* Overwrite record 37: a seek must separate input from output. */
    fseek(f, -(long)sizeof(int32_t), SEEK_CUR);
    int32_t neg = -v;
    fwrite(&neg, sizeof neg, 1, f);
    fseek(f, 0, SEEK_END);                     /* and output from input */
    long size2 = ftell(f);
    fseek(f, 36 * (long)sizeof(int32_t), SEEK_SET);
    int32_t three[3];
    size_t r2 = fread(three, sizeof three[0], 3, f);
    fclose(f);
    printf("after the update records 36..38 are %d %d %d; file still %ld bytes\n",
           (int)three[0], (int)three[1], (int)three[2], size2);
    CHECK(r1 == 1 && r2 == 3, "reads succeed");
    CHECK(size == 400 && v == 1369 && pos == 152, "37 * 4 = 148; 148 + 4 = 152");
    CHECK(three[0] == 1296 && three[1] == -1369 && three[2] == 1444 && size2 == 400, "in-place update");
}

/* ===========================================================================
 * 10.4 Binary files and portable formats
 * ========================================================================= */

static void ex_10_24(void)
{
    example("10.24", "the course's binary round trip");
    char path[4200];
    tpath(path, sizeof path, "students.bin");
    Student out[] = {
        { "Alice", 1001, 3.85 },
        { "Bob",   1002, 3.42 },
    };
    Student in[8];
    bool saved = save_students_binary(path, out, ARRAY_LEN(out));
    long size = path_size(path);
    size_t loaded = load_students_binary(path, in, ARRAY_LEN(in));
    printf("saved: %s, file %ld bytes, loaded %zu students:\n", saved ? "true" : "false", size, loaded);
    for (size_t i = 0; i < loaded; i++) {
        printf("  ");
        student_print(&in[i]);
    }
    CHECK(saved && size == 2 * (long)sizeof(Student) && size == 96 && loaded == 2, "2 x 48 bytes");
    CHECK(in[1].id == 1002 && in[1].gpa == 3.42 && strcmp(in[0].name, "Alice") == 0, "fields survive");
    remove(path);
}

static void ex_10_25(void)
{
    example("10.25", "what a Student dump contains");
    Student alice;
    memset(&alice, 0, sizeof alice);
    strcpy(alice.name, "Alice");
    alice.id = 1001;
    alice.gpa = 3.85;

    FILE *f = tmpfile();
    fwrite(&alice, sizeof alice, 1, f);
    long size = ftell(f);
    rewind(f);
    unsigned char raw[sizeof(Student)];
    size_t got = fread(raw, 1, sizeof raw, f);
    fclose(f);
    printf("sizeof(Student) = %zu; offsets: name %zu, id %zu, gpa %zu\n", sizeof(Student),
           offsetof(Student, name), offsetof(Student, id), offsetof(Student, gpa));
    printf("fwrite wrote %ld bytes\n", size);
    printf("bytes  0..7 : ");
    hex_bytes(raw, 8);
    printf("   (\"Alice\" and its NUL)\n");
    printf("bytes 32..35: ");
    hex_bytes(raw + 32, 4);
    printf("               (id = 1001 = 0x3e9, little-endian)\n");
    printf("bytes 36..39: ");
    hex_bytes(raw + 36, 4);
    printf("               (padding)\n");
    printf("bytes 40..47: ");
    hex_bytes(raw + 40, 8);
    printf("   (gpa 3.85)\n");
    uint16_t probe = 1;
    unsigned char first;
    memcpy(&first, &probe, 1);
    printf("this machine is %s-endian\n", first ? "little" : "big");
    CHECK(got == 48 && size == 48 && sizeof(Student) == 48, "48 bytes");
    CHECK(offsetof(Student, id) == 32 && offsetof(Student, gpa) == 40, "offsets 32 and 40");
    CHECK(raw[32] == 0xe9 && raw[33] == 0x03 && raw[34] == 0 && raw[35] == 0, "e9 03 00 00");
    CHECK(_Alignof(double) == 8 && offsetof(Student, gpa) - (offsetof(Student, id) + sizeof(int)) == 4,
          "4 padding bytes before the 8-aligned double");
    CHECK(first == 1, "little-endian host");
}

static void ex_10_26(void)
{
    example("10.26", "a truncated file");
    char path[4200], cut[4200];
    tpath(path, sizeof path, "full.bin");
    tpath(cut, sizeof cut, "cut.bin");
    Student out[2];
    memset(out, 0, sizeof out);
    strcpy(out[0].name, "Alice"); out[0].id = 1001; out[0].gpa = 3.85;
    strcpy(out[1].name, "Bob");   out[1].id = 1002; out[1].gpa = 3.42;
    save_students_binary(path, out, 2);
    unsigned char bytes[96];
    get_file(path, bytes, sizeof bytes);
    put_file(cut, bytes, 70);                 /* the writer died mid-record */

    Student in[8];
    size_t loaded = load_students_binary(cut, in, ARRAY_LEN(in));
    FILE *f = fopen(cut, "rb");
    size_t n = fread(in, sizeof in[0], 8, f);
    printf("70-byte file: load_students_binary returned %zu; fread: %zu, feof %d, ferror %d\n",
           loaded, n, feof(f) != 0, ferror(f) != 0);
    fclose(f);
    CHECK(loaded == 1 && n == 1, "70 / 48 = 1 complete record");
    CHECK(strcmp(in[0].name, "Alice") == 0 && in[0].id == 1001, "the complete record is intact");
    remove(path);
    remove(cut);
}

static void put_u32_le(unsigned char *p, uint32_t v)
{
    for (int i = 0; i < 4; i++) p[i] = (unsigned char)(v >> (8 * i));
}
static uint32_t get_u32_le(const unsigned char *p)
{
    uint32_t v = 0;
    for (int i = 0; i < 4; i++) v |= (uint32_t)p[i] << (8 * i);
    return v;
}
static void put_u32_be(unsigned char *p, uint32_t v)
{
    for (int i = 0; i < 4; i++) p[i] = (unsigned char)(v >> (8 * (3 - i)));
}
static uint32_t get_u32_be(const unsigned char *p)
{
    uint32_t v = 0;
    for (int i = 0; i < 4; i++) v |= (uint32_t)p[i] << (8 * (3 - i));
    return v;
}
static void put_u64_le(unsigned char *p, uint64_t v)
{
    for (int i = 0; i < 8; i++) p[i] = (unsigned char)(v >> (8 * i));
}
static uint64_t get_u64_le(const unsigned char *p)
{
    uint64_t v = 0;
    for (int i = 0; i < 8; i++) v |= (uint64_t)p[i] << (8 * i);
    return v;
}
static void put_u16_le(unsigned char *p, uint16_t v)
{
    p[0] = (unsigned char)v;
    p[1] = (unsigned char)(v >> 8);
}
static uint16_t get_u16_le(const unsigned char *p)
{
    return (uint16_t)(p[0] | p[1] << 8);
}

static void ex_10_27(void)
{
    example("10.27", "integers and doubles byte by byte");
    unsigned char le[4], be[4], native[4];
    put_u32_le(le, 1001);
    put_u32_be(be, 1001);
    uint32_t x = 1001;
    memcpy(native, &x, 4);
    printf("1001 little-endian: ");
    hex_bytes(le, 4);
    printf("\n1001 big-endian:    ");
    hex_bytes(be, 4);
    printf("\nmemcpy on this host: ");
    hex_bytes(native, 4);
    printf("\ndecoded: %u and %u\n", (unsigned)get_u32_le(le), (unsigned)get_u32_be(be));
    CHECK(le[0] == 0xe9 && le[1] == 0x03 && be[2] == 0x03 && be[3] == 0xe9, "byte orders");
    CHECK(get_u32_le(le) == 1001 && get_u32_be(be) == 1001, "decoders invert encoders");
    CHECK(memcmp(native, le, 4) == 0, "x86-64 stores little-endian");
    unsigned char big[4];
    put_u32_le(big, 0xDEADBEEFu);
    CHECK(get_u32_le(big) == 0xDEADBEEFu && big[0] == 0xef, "high bit survives (unsigned shifts)");
}

static void ex_10_27b(void)
{
    double g = 3.85;
    uint64_t bits;
    memcpy(&bits, &g, sizeof bits);
    unsigned char b[8];
    put_u64_le(b, bits);
    uint64_t back_bits = get_u64_le(b);
    double back;
    memcpy(&back, &back_bits, sizeof back);
    unsigned sign = (unsigned)(bits >> 63);
    unsigned expo = (unsigned)((bits >> 52) & 0x7ff);
    uint64_t frac = bits & 0xFFFFFFFFFFFFFull;
    printf("3.85 = 0x%016llx: sign %u, exponent %u (2^%d), fraction 0x%013llx\n",
           (unsigned long long)bits, sign, expo, (int)expo - 1023, (unsigned long long)frac);
    printf("little-endian bytes: ");
    hex_bytes(b, 8);
    printf("\ndecoded %.17g, bit-identical: %s\n", back, back_bits == bits ? "yes" : "no");
    CHECK(bits == 0x400ECCCCCCCCCCCDull, "IEEE 754 pattern of 3.85");
    CHECK(sign == 0 && expo == 1024, "3.85 = 1.925 * 2^1");
    CHECK_CLOSE((1.0 + (double)frac / 4503599627370496.0) * 2.0, 3.85, 1e-16, "fields rebuild the value");
    CHECK(back == g && back_bits == bits, "exact round trip");
}

enum { WIRE_STUDENT = 32 + 4 + 8 };

static void student_encode(const Student *s, unsigned char out[WIRE_STUDENT])
{
    memcpy(out, s->name, 32);
    put_u32_le(out + 32, (uint32_t)s->id);
    uint64_t bits;
    memcpy(&bits, &s->gpa, sizeof bits);
    put_u64_le(out + 36, bits);
}

static void student_decode(const unsigned char in[WIRE_STUDENT], Student *s)
{
    memset(s, 0, sizeof *s);
    memcpy(s->name, in, 32);
    s->id = (int)get_u32_le(in + 32);
    uint64_t bits = get_u64_le(in + 36);
    memcpy(&s->gpa, &bits, sizeof bits);
}

static const unsigned char ALICE_GOLDEN[WIRE_STUDENT] = {
    'A', 'l', 'i', 'c', 'e', 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0xe9, 0x03, 0x00, 0x00,
    0xcd, 0xcc, 0xcc, 0xcc, 0xcc, 0xcc, 0x0e, 0x40,
};

static void ex_10_28(void)
{
    example("10.28", "the 44-byte record and its golden bytes");
    Student alice;
    memset(&alice, 0, sizeof alice);
    strcpy(alice.name, "Alice");
    alice.id = 1001;
    alice.gpa = 3.85;
    unsigned char wire[WIRE_STUDENT];
    student_encode(&alice, wire);
    FILE *f = tmpfile();
    fwrite(wire, 1, sizeof wire, f);
    long size = ftell(f);
    rewind(f);
    unsigned char back_bytes[WIRE_STUDENT];
    size_t got = fread(back_bytes, 1, sizeof back_bytes, f);
    fclose(f);
    Student back;
    student_decode(back_bytes, &back);
    printf("record: %ld bytes on disk (struct: %zu)\n", size, sizeof(Student));
    printf("bytes 32..43: ");
    hex_bytes(wire + 32, 12);
    printf("\nmatches golden vector: %s; decoded: ", memcmp(wire, ALICE_GOLDEN, WIRE_STUDENT) == 0 ? "yes" : "no");
    student_print(&back);
    CHECK(size == 44 && got == 44, "44 bytes");
    CHECK(memcmp(wire, ALICE_GOLDEN, WIRE_STUDENT) == 0, "golden bytes");
    CHECK(memcmp(&back, &alice, sizeof alice) == 0, "decode(encode(x)) == x");
}

/* A complete file format: 12-byte header + count records of 44 bytes. */
enum { HEADER_SIZE = 12, FORMAT_VERSION = 1 };
static const unsigned char MAGIC[4] = { 'C', 'S', 'T', 'U' };

enum load_status { L_OK, L_IO, L_MAGIC, L_VERSION, L_COUNT, L_NAME, L_GPA };
static const char *const L_NAMES[] = { "ok", "I/O error or short header", "bad magic",
                                       "unsupported version", "count exceeds file size",
                                       "name not terminated", "gpa not finite" };

static bool save_students_v1(FILE *f, const Student *s, uint32_t count)
{
    unsigned char h[HEADER_SIZE];
    memcpy(h, MAGIC, 4);
    put_u16_le(h + 4, FORMAT_VERSION);
    put_u16_le(h + 6, 0);                       /* reserved, must be 0 */
    put_u32_le(h + 8, count);
    if (fwrite(h, 1, sizeof h, f) != sizeof h) return false;
    for (uint32_t i = 0; i < count; i++) {
        unsigned char rec[WIRE_STUDENT];
        Student tmp;
        memset(&tmp, 0, sizeof tmp);            /* no stray bytes after the NUL */
        snprintf(tmp.name, sizeof tmp.name, "%s", s[i].name);
        tmp.id = s[i].id;
        tmp.gpa = s[i].gpa;
        student_encode(&tmp, rec);
        if (fwrite(rec, 1, sizeof rec, f) != sizeof rec) return false;
    }
    return fflush(f) == 0;
}

/* Load from an untrusted stream. *count is in/out: capacity in, records out. */
static enum load_status load_students_v1(FILE *f, Student *out, uint32_t *count)
{
    unsigned char h[HEADER_SIZE];
    if (fseek(f, 0, SEEK_END) != 0) return L_IO;
    long size = ftell(f);
    rewind(f);
    if (size < HEADER_SIZE || fread(h, 1, sizeof h, f) != sizeof h) return L_IO;
    if (memcmp(h, MAGIC, 4) != 0) return L_MAGIC;
    if (get_u16_le(h + 4) != FORMAT_VERSION || get_u16_le(h + 6) != 0) return L_VERSION;
    uint32_t n = get_u32_le(h + 8);
    if ((uint64_t)n * WIRE_STUDENT > (uint64_t)(size - HEADER_SIZE) || n > *count) return L_COUNT;
    for (uint32_t i = 0; i < n; i++) {
        unsigned char rec[WIRE_STUDENT];
        if (fread(rec, 1, sizeof rec, f) != sizeof rec) return L_IO;
        if (memchr(rec, '\0', 32) == NULL) return L_NAME;
        student_decode(rec, &out[i]);
        if (!isfinite(out[i].gpa)) return L_GPA;
    }
    *count = n;
    return L_OK;
}

static const Student CLASS[2] = { { "Alice", 1001, 3.85 }, { "Bob", 1002, 3.42 } };

static void ex_10_29(void)
{
    example("10.29", "a header, and rejecting corrupt files");
    FILE *f = tmpfile();
    bool ok = save_students_v1(f, CLASS, 2);
    long size = ftell(f);
    rewind(f);
    unsigned char h[HEADER_SIZE];
    size_t hn = fread(h, 1, sizeof h, f);
    CHECK(hn == HEADER_SIZE, "header read");
    printf("saved: %s; file %ld bytes = %d header + 2 x %d\n", ok ? "true" : "false", size,
           HEADER_SIZE, WIRE_STUDENT);
    printf("header: ");
    hex_bytes(h, HEADER_SIZE);
    printf("  (\"CSTU\", version 1, reserved 0, count 2)\n");
    Student in[4];
    uint32_t n = 4;
    enum load_status st = load_students_v1(f, in, &n);
    printf("load: %s, %u records; ", L_NAMES[st], (unsigned)n);
    student_print(&in[1]);
    fclose(f);
    CHECK(ok && size == 100 && size == HEADER_SIZE + 2 * WIRE_STUDENT, "12 + 88 = 100 bytes");
    CHECK(st == L_OK && n == 2 && in[1].id == 1002 && in[1].gpa == 3.42, "round trip");
}

/* Build a valid 2-record image, corrupt it with one edit, load it. */
static enum load_status load_corrupted(int which, size_t *len_out)
{
    unsigned char img[HEADER_SIZE + 2 * WIRE_STUDENT];
    FILE *f = tmpfile();
    save_students_v1(f, CLASS, 2);
    rewind(f);
    size_t len = fread(img, 1, sizeof img, f);
    fclose(f);
    double nan_value = NAN;
    uint64_t nan_bits;
    switch (which) {
    case 1: img[0] = 'X'; break;                               /* magic */
    case 2: put_u16_le(img + 4, 2); break;                     /* version 2 */
    case 3: put_u32_le(img + 8, 1000000); break;               /* huge count */
    case 4: len -= 10; break;                                  /* truncated */
    case 5: memset(img + HEADER_SIZE, 'A', 32); break;         /* no NUL */
    case 6: memcpy(&nan_bits, &nan_value, 8);
            put_u64_le(img + HEADER_SIZE + 36, nan_bits); break;
    default: break;
    }
    f = tmpfile();
    fwrite(img, 1, len, f);
    Student in[4];
    uint32_t n = 4;
    enum load_status st = load_students_v1(f, in, &n);
    fclose(f);
    *len_out = len;
    return st;
}

static void ex_10_29b(void)
{
    printf("loading corrupted copies:\n");
    static const char *const what[] = { "intact file", "first byte changed", "version set to 2",
                                        "count set to 1000000", "last 10 bytes cut",
                                        "name filled with 'A'", "gpa set to NaN" };
    static const enum load_status want[] = { L_OK, L_MAGIC, L_VERSION, L_COUNT, L_COUNT, L_NAME, L_GPA };
    for (int i = 0; i < 7; i++) {
        size_t len;
        enum load_status st = load_corrupted(i, &len);
        printf("%-21s (%3zu bytes) -> %s\n", what[i], len, L_NAMES[st]);
        CHECK(st == want[i], "case %d diagnosed", i);
    }
}

static void ex_10_30(void)
{
    example("10.30", "text that round-trips a double");
    double x = 0.1 + 0.2;
    char g6[64], g17[64];
    snprintf(g6, sizeof g6, "%g", x);
    snprintf(g17, sizeof g17, "%.17g", x);
    double back6 = strtod(g6, NULL), back17 = strtod(g17, NULL);
    printf("x = 0.1 + 0.2\n%%g    -> %-20s reads back equal: %s\n", g6, back6 == x ? "yes" : "no");
    printf("%%.17g -> %-20s reads back equal: %s\n", g17, back17 == x ? "yes" : "no");
    FILE *f = tmpfile();
    long csv = 0;
    for (int i = 0; i < 2; i++) csv += fprintf(f, "%s,%d,%.17g\n", CLASS[i].name, CLASS[i].id, CLASS[i].gpa);
    rewind(f);
    char line[128];
    bool exact = true;
    for (int i = 0; i < 2 && fgets(line, sizeof line, f) != NULL; i++) {
        char *p = strrchr(line, ',');
        exact = exact && p != NULL && strtod(p + 1, NULL) == CLASS[i].gpa;
    }
    fclose(f);
    printf("CSV with %%.17g: %ld bytes for 2 students, gpa exact after reading back: %s\n",
           csv, exact ? "yes" : "no");
    CHECK(strcmp(g6, "0.3") == 0 && back6 != x, "%%g loses the last bits");
    CHECK(strcmp(g17, "0.30000000000000004") == 0 && back17 == x, "17 significant digits suffice");
    CHECK(DBL_DECIMAL_DIG == 17, "DBL_DECIMAL_DIG");
    CHECK(csv == 58 && exact, "CSV size and exactness");
}

/* ===========================================================================
 * Exercise answers (not quoted in the chapter)
 * ========================================================================= */

static void exercise_answers(void)
{
    printf("\n--- Exercise answers\n");

    /* 10.1: Windows text mode would read "a\nb\n": 4 bytes. Size of the
     * course's file with CRLF endings: 114 + 4 = 118. */
    CHECK(114 + 4 == 118, "ex 10.1: CRLF adds one byte per line");

    /* 10.4: "r+" on "old\n" writing "NEWER" -> "NEWER" (5 bytes, extends). */
    {
        char path[4200], buf[16];
        tpath(path, sizeof path, "ex.txt");
        put_file(path, "old\n", 4);
        FILE *f = fopen(path, "r+");
        fputs("NEWER", f);
        fclose(f);
        long n = get_file(path, buf, sizeof buf);
        printf("ex 10.4: r+ NEWER over old\\n -> %ld bytes\n", n);
        CHECK(n == 5 && memcmp(buf, "NEWER", 5) == 0, "ex 10.4: r+ overwrites then extends");
        remove(path);
    }

    /* 10.7: with "a" the course's demo run twice gives 8 lines. */
    {
        char path[4200];
        tpath(path, sizeof path, "twice.txt");
        for (int run = 0; run < 2; run++) {
            FILE *f = fopen(path, "a");
            for (size_t i = 0; i < 4; i++) fprintf(f, "line\n");
            fclose(f);
        }
        long size = path_size(path);
        CHECK(size == 40, "ex 10.7: append twice doubles the file");
        remove(path);
    }

    /* 10.11: fgets(buf, 256) on a 300-char line: 2 calls; read_file_lines counts 2. */
    {
        char path[4200];
        tpath(path, sizeof path, "long.txt");
        char longline[301];
        memset(longline, 'q', 300);
        longline[300] = '\0';
        const char *one[] = { longline };
        write_lines_to_file(path, one, 1);
        FILE *f = fopen(path, "r");
        char buf[256];
        int calls = 0;
        size_t first = 0;
        while (fgets(buf, sizeof buf, f) != NULL) {
            if (calls == 0) first = strlen(buf);
            calls++;
        }
        fclose(f);
        printf("ex 10.11: 300-char line, buffer 256: %d calls, first %zu chars\n", calls, first);
        CHECK(calls == 2 && first == 255, "ex 10.11: split into 255 + 46 (45 q + newline)");
        remove(path);
    }

    /* 10.13: reading 1,000,000-char line from cap 16: 16 * 2^16 = 1048576 >= 1000001 -> 16 doublings. */
    {
        int k = 0;
        size_t cap = 16;
        while (cap < 1000001) { cap *= 2; k++; }
        CHECK(k == 16 && cap == 1048576, "ex 10.13: 16 doublings");
    }

    /* 10.15: fscanf("%d") on "  42abc" returns 1 with 42, leaves "abc". */
    {
        FILE *f = tmpfile();
        fputs("  42abc", f);
        rewind(f);
        int v = 0;
        int r = fscanf(f, "%d", &v);
        int c = fgetc(f);
        fclose(f);
        CHECK(r == 1 && v == 42 && c == 'a', "ex 10.15: %%d stops at the first non-digit");
    }

    /* 10.12: wc-style counts of a file without trailing newline: "a\nb" -> 1 line. */
    {
        FILE *f = tmpfile();
        fputs("a\nb", f);
        rewind(f);
        int c, nl = 0, ok = 0;
        char buf[8];
        while ((c = fgetc(f)) != EOF) nl += c == '\n';
        rewind(f);
        while (fgets(buf, sizeof buf, f) != NULL) ok++;
        fclose(f);
        CHECK(nl == 1 && ok == 2, "ex 10.12: wc counts 1 newline, fgets returns 2 lines");
    }

    /* 10.14: snprintf truncates but returns the full length. */
    {
        char buf[8];
        volatile int big = 123456789;   /* volatile: GCC would warn at compile time */
        int n = snprintf(buf, sizeof buf, "%d", big);
        CHECK(n == 9 && strcmp(buf, "1234567") == 0, "ex 10.14: n = 9, buf = 1234567");
    }

    /* 10.19: fseek clears the end-of-file indicator; the data reads again. */
    {
        FILE *f = tmpfile();
        fputs("xy", f);
        rewind(f);
        while (fgetc(f) != EOF) { }
        bool eof_before = feof(f) != 0;
        fseek(f, 0, SEEK_SET);
        bool eof_after = feof(f) != 0;
        int c = fgetc(f);
        fclose(f);
        CHECK(eof_before && !eof_after && c == 'x', "ex 10.19: fseek clears EOF");
    }

    /* 10.21: 1000 bytes, 64-byte full buffer: floor(1000/64) = 15 automatic writes + 1 at close. */
    {
        long first;
        int full = count_writes(_IOFBF, 64, 1000, &first);
        printf("ex 10.21: 1000 bytes, 64-byte buffer: %d writes\n", full);
        CHECK(full == 16, "ex 10.21: 15 + 1 writes");
    }

    /* 10.22: 10^5 lines of 11 bytes with an 8192 buffer: ceil(1100000/8192) = 135. */
    CHECK((1100000 + 8191) / 8192 == 135, "ex 10.22: 135 writes with BUFSIZ");

    /* 10.25: record 99 at offset 396; 100 records of int32 = 400. */
    CHECK(99 * 4 == 396 && 99 * 99 == 9801, "ex 10.25");

    /* 10.27: a struct { char c; double d; int i; } is 24 bytes on LP64;
     * reordered { double d; int i; char c; } is 16. */
    {
        struct bad { char c; double d; int i; };
        struct good { double d; int i; char c; };
        CHECK(sizeof(struct bad) == 24 && sizeof(struct good) == 16, "ex 10.27: 24 vs 16 bytes");
        CHECK(offsetof(struct bad, d) == 8 && offsetof(struct bad, i) == 16, "ex 10.30 offsets");
    }

    /* 10.26: name 32 + int 4 = 36, a multiple of 4, so with 4-byte double
     * alignment gpa sits at 36 and the struct is 44 bytes; 88 / 48 = 1. */
    CHECK((32 + 4) % 4 == 0 && 36 + 8 == 44 && 88 / 48 == 1, "ex 10.26: foreign layout");
    CHECK_CLOSE((48.0 - 44.0) / 48.0, 0.0833, 0.001, "ex 10.28: padding is 8.3% of the record");

    /* 10.28: 1000 students: raw 48000 bytes, wire 44000, v1 file 44012. */
    CHECK(1000 * 48 == 48000 && 1000 * 44 + 12 == 44012, "ex 10.28: sizes");

    /* 10.29: -1 as u32 LE = ff ff ff ff; 0x12345678 LE = 78 56 34 12. */
    {
        unsigned char b[4];
        put_u32_le(b, (uint32_t)-1);
        CHECK(b[0] == 0xff && b[3] == 0xff && get_u32_le(b) == 0xFFFFFFFFu, "ex 10.29: -1");
        CHECK((int)get_u32_le(b) == -1, "ex 10.29: back to int -1 (implementation-defined, GCC wraps)");
        put_u32_le(b, 0x12345678u);
        CHECK(b[0] == 0x78 && b[1] == 0x56 && b[2] == 0x34 && b[3] == 0x12, "ex 10.29: 0x12345678");
    }

    /* 10.29: -2.0 = 0xc000000000000000; 1.0 = 0x3ff0000000000000. */
    {
        double m2 = -2.0, one = 1.0;
        uint64_t a, b;
        memcpy(&a, &m2, 8);
        memcpy(&b, &one, 8);
        CHECK(a == 0xC000000000000000ull && b == 0x3FF0000000000000ull, "ex 10.29: bit patterns");
        unsigned char le[8];
        put_u64_le(le, a);
        CHECK(le[0] == 0 && le[6] == 0 && le[7] == 0xc0, "ex 10.29: -2.0 little-endian ends in c0");
        CHECK(0xe9ul << 24 > (unsigned long)INT_MAX && 0x80ul << 24 > (unsigned long)INT_MAX,
              "ex 10.30: a byte >= 0x80 shifted by 24 exceeds INT_MAX");
    }

    /* 10.31: count field u32 -> at most 4294967295 records: file size
     * 12 + 44 * (2^32 - 1) bytes. */
    {
        uint64_t max = 12 + 44ull * 4294967295ull;
        printf("ex 10.31: largest v1 file %llu bytes\n", (unsigned long long)max);
        CHECK(max == 188978560992ull, "ex 10.31: about 189 GB");
    }

    /* 10.31: overflow check: n * 44 in 32 bits wraps for n = 97612894:
     * 97612894 * 44 = 4294967336 = 2^32 + 40. */
    {
        uint32_t n = 97612894u;
        uint32_t wrapped = n * 44u;
        uint64_t wide = (uint64_t)n * 44u;
        CHECK(wrapped == 40 && wide == 4294967336ull, "ex 10.31: 32-bit product wraps to 40");
    }

    /* 10.32: %.17g of 3.85 is 3.8500000000000001; %.2f prints 3.85 which reads back equal. */
    {
        char s[64];
        snprintf(s, sizeof s, "%.17g", 3.85);
        CHECK(strcmp(s, "3.8500000000000001") == 0, "ex 10.32: %%.17g of 3.85");
        CHECK(strtod("3.85", NULL) == 3.85, "ex 10.32: 3.85 reads back to the same double");
        snprintf(s, sizeof s, "%.15g", 0.1 + 0.2);
        CHECK(strcmp(s, "0.3") == 0, "ex 10.32: 15 digits are not enough for 0.1+0.2");
    }
}

int main(void)
{
    const char *base = getenv("TMPDIR");
    if (base == NULL || base[0] == '\0') base = "/tmp";
    snprintf(g_dir, sizeof g_dir, "%s/ch10-XXXXXX", base);
    if (mkdtemp(g_dir) == NULL) {
        perror("mkdtemp");
        return 1;
    }

    ex_10_1();  ex_10_2();  ex_10_3();  ex_10_4();  ex_10_5();  ex_10_6();
    ex_10_7();  ex_10_8();  ex_10_9(); ex_10_10();
    ex_10_11(); ex_10_12(); ex_10_13(); ex_10_14(); ex_10_15(); ex_10_16();
    ex_10_17(); ex_10_18(); ex_10_19(); ex_10_20(); ex_10_21(); ex_10_22();
    ex_10_23(); ex_10_24(); ex_10_25(); ex_10_26(); ex_10_27(); ex_10_27b();
    ex_10_28(); ex_10_29(); ex_10_29b(); ex_10_30();
    exercise_answers();

    /* Everything was removed as it went; the directory must now be empty. */
    if (remove(g_dir) != 0) CHECK(0, "temporary directory not empty: %s", strerror(errno));
    return book_finish(10);
}
