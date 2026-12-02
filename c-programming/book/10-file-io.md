# Chapter 10 — File I/O

Every program so far has lived and died inside one run. Its arrays, lists
and hash tables vanish when `main` returns, and the only trace it leaves is
what it printed. Real programs need memory that outlasts them: a
simulation writes a trajectory that a plotting script reads tomorrow, a
compiler reads source files and writes object files, a database promises
that a committed transaction survives a power cut. All of this goes
through *files*, and in C through the `FILE *` streams of `<stdio.h>`
(C11 §7.21).

File I/O looks like the easiest part of C. Open, write, close; three
calls, and the course's `demo_file_io` does exactly that. The difficulty
is hidden in what those calls do not tell you. `fprintf` can report
success for data that never reaches the disk. A loop written with `feof`
processes the last line twice. A `char` that holds the result of `fgetc`
stops reading at the first byte `0xFF`. A struct written with `fwrite`
carries the host's byte order and padding, and possibly a few bytes of
stale stack memory, into a file that another machine cannot read. Each of
these is a real bug in real software, and each follows from a rule that
can be stated exactly.

The chapter follows the path of a byte: streams and their lifecycle
([§10.1](#101-streams-and-the-file-lifecycle)), text
([§10.2](#102-text-io)), the buffers between a program and the disk
([§10.3](#103-buffering-and-the-path-to-the-disk)), and binary formats
that any machine can read ([§10.4](#104-binary-files-and-portable-formats)). After it you can
write file-handling code that checks every failure, survives truncated and
hostile input, and produces files that are still readable on other
machines and in twenty years.

It builds on strings ([Chapter 3](03-arrays-strings.md#331-the-null-terminated-convention)),
struct layout ([Chapter 6](06-structs-enums-unions.md#622-the-layout-rules))
and ownership ([Chapter 7](07-dynamic-memory.md#721-ownership)), and
previews the shifts of [Chapter 11](11-bit-manipulation.md#1113-shifts-and-the-rules-of-657). Numbers are for the book's platform: x86-64 Linux, GCC 13.3,
glibc 2.39, LP64. The program `book/examples/ch10.c` writes only inside a
private `mkdtemp` directory in the system temporary directory, or to
`tmpfile()` streams, and removes everything before it exits.

## 10.1 Streams and the FILE Lifecycle

A C program never touches a disk directly. It asks the C library for a
*stream*, the library asks the operating system for a *file descriptor*,
and the operating system talks to the device. This sub chapter covers the
top layer.

### 10.1.1 What a Stream Is

The standard describes input and output in terms of streams, not files,
because the same functions read a disk file, a terminal, a pipe from
another program, or a network socket.

#### Files, Streams and FILE *

A *file*, to the operating system, is a named sequence of bytes. A
*stream* (C11 §7.21.2) is the C library's view of a source or sink of
bytes: an ordered sequence of characters that you read from the front or
append to the back, with a *file position* that marks where the next read
or write happens. The type `FILE` is an object that holds everything the
library needs to manage one stream: the operating system's handle for the
file, the current position, an *error indicator*, an *end-of-file
indicator*, and a *buffer*, a block of memory in your process where bytes
wait before they go to or come from the operating system. You never
declare a `FILE` yourself. `fopen` creates one and hands you a pointer to
it, and every other function takes that pointer.

Think of a library's loan desk. The file is a book in stacks you may not
enter. `fopen` is the request slip: the clerk fetches the book, puts a
bookmark in it, and gives you a ticket (`FILE *`). With the ticket you ask
for pages (`fgets`, `fread`) or dictate new ones (`fprintf`, `fwrite`).
Only when you return the ticket (`fclose`) does the clerk file your
dictated pages into the book.

Python's `open()` returns the same kind of object; in C the stream is an
argument instead, so `f.write(s)` becomes `fputs(s, f)`. The big
difference is cleanup: Python's `with` block closes the file even when an
exception is raised, while in C every path out of a function must close
what it opened, by hand. The course's `write_lines_to_file` shows the
lifecycle: open, check for `NULL`, use, close:

```c
static bool write_lines_to_file(const char *path, const char *const *lines,
                                size_t count)
{
    FILE *f = fopen(path, "w");
    if (f == NULL) {
        fprintf(stderr, "cannot open %s for writing: %s\n", path, strerror(errno));
        return false;
    }
    for (size_t i = 0; i < count; i++) {
        fprintf(f, "%s\n", lines[i]);
    }
    fclose(f);
    return true;
}
```

**Example 10.1** (the course's text round trip). The program calls the
course's three text functions on a file in its temporary directory:
`write_lines_to_file` writes three lines, `append_line_to_file` adds a
fourth, and `read_file_lines` reads them back with `fgets` and prints
each one.

```text
--- Example 10.1: the course's text round trip
write_lines_to_file: true, append_line_to_file: true
  line 1: First line written from C.
  line 2: Files are streams of bytes.
  line 3: Always check fopen's return value.
  line 4: This line was appended.
read_file_lines returned 4; file size 114 bytes
```

The size is a hand count: the four lines have 26, 27, 34 and 23
characters, and each is followed by one newline byte, so the file holds
`26 + 27 + 34 + 23 + 4 = 114` bytes. Nothing else is stored: no length
field, no end-of-file marker, no record of where the lines end except the
`'\n'` bytes themselves. A file is a sequence of bytes, and every
structure it has is a convention between the writer and the reader.

#### Text and Binary Streams

C11 §7.21.2 distinguishes two kinds of stream. A *text stream* is a
sequence of lines, each ending in a newline character. The library may
translate characters on the way in and out to match the host's
conventions, so what you read back is guaranteed to equal what you wrote
only if the data consists of printing characters, tabs and newlines, no
line ends with a space, and the last character is a newline (§7.21.2p2).
A *binary stream* is an ordered sequence of bytes that reads back exactly
as written, except that an implementation may append null bytes at the
end (§7.21.2p3).

The distinction exists because operating systems disagree about line
endings. Unix ends a line with one byte, `'\n'` (0x0a). Windows ends it
with two, carriage return and line feed (`"\r\n"`, 0x0d 0x0a). On
Windows a text stream translates: writing `'\n'` produces two bytes on
disk, and reading `"\r\n"` delivers a single `'\n'`. A binary stream does
no translation. You choose the kind with the mode string: a `b` in it
(`"rb"`, `"wb"`) asks for a binary stream.

**Example 10.2** (text and binary mode read the same bytes on POSIX). The
program writes the five bytes `a \r \n b \n` in binary, then reads them
back once in text mode `"r"` and once in binary mode `"rb"`.

```text
--- Example 10.2: text and binary mode read the same bytes on POSIX
mode r   reads 5 bytes: 61 0d 0a 62 0a
mode rb  reads 5 bytes: 61 0d 0a 62 0a
```

On Linux the two modes are identical: POSIX requires the `b` to be
ignored. On Windows the text read would return four bytes, `61 0a 62 0a`.
So: always put `b` in the mode for binary data, even on Linux, and expect
a stray `'\r'` before `'\n'` in text files that came from Windows.

#### The Three Standard Streams

Three streams are open before `main` starts (C11 §7.21.3p7): `stdin`, the
standard input; `stdout`, the standard output; and `stderr`, the
standard error. `printf(...)` is `fprintf(stdout, ...)` and
`getchar()` is `getc(stdin)`. The shell connects them to the terminal by
default, and redirection (`./prog < in.txt > out.txt 2> err.txt`)
connects them to files instead, without the program knowing.

Underneath, each stream wraps a *file descriptor*, a small integer that
indexes the process's table of open files in the kernel. POSIX fixes the
first three: 0 for standard input, 1 for standard output, 2 for standard
error. `fileno(f)` (POSIX, not C) returns the descriptor of a stream.

**Example 10.3** (the standard streams and stdio's limits). The program
prints the descriptors of the three standard streams and four constants
from `<stdio.h>`.

```text
--- Example 10.3: the standard streams and stdio's limits
fileno: stdin 0, stdout 1, stderr 2
EOF = -1, BUFSIZ = 8192, FOPEN_MAX = 16, FILENAME_MAX = 4096
```

The standard fixes only lower bounds and signs, and the program checks
them (C11 §7.21.1 to §7.21.3). `EOF` must be a negative `int`, so that it differs from
every byte value 0 to 255 that a read can return; glibc uses −1.
`BUFSIZ`, the default buffer size for `setbuf`, must be at least 256;
glibc uses 8192. `FOPEN_MAX`, the number of streams the implementation
*guarantees* you can have open at once, must be at least 8; glibc says 16
but in practice allows as many as the kernel's descriptor limit
([§10.1.3](#1013-closing-files-and-owning-resources)). `FILENAME_MAX` is the size of an array large enough for the
longest file name the implementation guarantees it can open. Every value
other than the signs is specific to glibc.

`stderr` exists because `stdout` is usually the program's *product*, the
data a pipeline passes on; diagnostics written there would corrupt it.
The course's file functions report failures on `stderr`.

#### Exercises

**Exercise 10.1.** The course's file from Example 10.1 is copied to a
Windows machine by a tool that converts line endings. How many bytes does
it hold there? What would Example 10.2's `"r"` line print if the program
ran on Windows?

<details><summary>Answer</summary>

Each of the four `'\n'` becomes `"\r\n"`, so the file grows by four bytes
to `114 + 4 = 118`. On Windows the text-mode read of the five bytes
`61 0d 0a 62 0a` delivers `61 0a 62 0a`: four bytes, because the `"\r\n"`
pair reads as one `'\n'`. The lone `'\n'` at the end is delivered
unchanged.

</details>

**Exercise 10.2.** Why is it useful for `stderr` to have no buffer at
all, even though that makes every write to it a separate system call?

<details><summary>Answer</summary>

Diagnostics matter most when something goes wrong, and that is when a
program is likely to crash before it flushes a buffer. An unbuffered
`stderr` puts each message into the kernel as soon as it is written, so
the last message before a crash is never lost. Error output is small, so
the extra system calls cost little. The standard only requires that
`stderr` is "not fully buffered" (C11 §7.21.3p7); glibc makes it unbuffered.

</details>

**Exercise 10.3.** A program prints `printf("step 1\n")`, then
`fprintf(stderr, "warning\n")`, then `printf("step 2\n")`. Predict the
order of the three lines (a) on a terminal and (b) when run as
`./prog > log.txt 2>&1`, which sends both streams to the same file.

<details><summary>Answer</summary>

(a) On a terminal glibc line-buffers `stdout`: step 1, warning, step 2.
(b) Redirected, `stdout` is fully buffered and `stderr` unbuffered, so
"warning" arrives first and both `stdout` lines at exit: warning, step 1,
step 2 ([§10.3.1](#1031-the-stdio-buffer)). `fflush(stdout)` before
writing to `stderr` restores the intended order.

</details>

### 10.1.2 Opening Files: Modes and Failure

`fopen` (C11 §7.21.5.3) takes a file name and a *mode string* and returns a
stream or `NULL`.

#### The Mode String

The mode is a short string built from a base letter and optional flags.

| Mode | Opens for | File missing | File exists | Starts at |
|---|---|---|---|---|
| `"r"` | reading | fails | kept | start |
| `"w"` | writing | created | truncated to 0 bytes | start |
| `"a"` | appending | created | kept | end, for every write |
| `"r+"` | reading and writing | fails | kept | start |
| `"w+"` | reading and writing | created | truncated | start |
| `"a+"` | reading and appending | created | kept | reads at start, writes at end |

A `b` anywhere after the first letter (`"rb"`, `"r+b"`, `"rb+"`) makes the
stream binary. C11 added one more flag: an `x` after `w` (`"wx"`,
`"wbx"`, `"w+x"`) means *exclusive*: `fopen` fails if the file already
exists, instead of truncating it (C11 §7.21.5.3p5). The `+` modes are called
*update* modes; [§10.3.2](#1032-errors-durability-and-positioning) covers the rule they impose on switching between
reading and writing.

Two rows deserve a warning. `"w"` destroys an existing file the moment
`fopen` succeeds, before a byte is written. And `"a"` is stronger than
"start at the end": C11 §7.21.5.3p6 says that all writes go to the current
end of file, *regardless of intervening calls to `fseek`*. On POSIX the
library opens the file with the `O_APPEND` flag, and the kernel moves the
position to the end atomically before every write, so several processes
appending to one log file never overwrite each other's lines.

**Example 10.4** (what each mode does to an existing file). For each mode
the program first creates a file holding the four bytes `"old\n"`, opens
it, writes `"NEW"` if the mode allows writing, closes it, and prints the
file's contents. For the append modes it first calls
`fseek(f, 0, SEEK_SET)`, asking for the start of the file.

```text
--- Example 10.4: what each mode does to an existing file
each run starts from a file holding "old\n"
r    read-only "old\n"
w    wrote NEW "NEW"
a    wrote NEW "old\nNEW"
r+   wrote NEW "NEW\n"
w+   wrote NEW "NEW"
a+   wrote NEW "old\nNEW"
wx   fopen failed: File exists
```

`"w"` and `"w+"` truncated the old contents; `"a"` and `"a+"` ignored
the `fseek` and wrote at the end. `"r+"` wrote at position 0, so `"NEW"`
replaced `"old"` and left the newline: update mode *overwrites*, it never
inserts. `"wx"` refused to touch the existing file.

#### When fopen Fails: errno and strerror

`fopen` returns `NULL` when the file does not exist (for `"r"`), the user
lacks permission, the path names a directory, the process has too many
files open, and so on. Using the `NULL` as a stream is undefined
behaviour, so every `fopen` must be followed by a check.

To say *why* it failed, C provides `errno` (C11 §7.5), an `int` lvalue in
`<errno.h>` that library functions set to a positive error number on
failure, and `strerror` (§7.24.6.2), which turns the number into a
message. Two precise points: the C standard does not require `fopen`
to set `errno` (POSIX does); and `errno` is meaningful only right after a
call that reported failure, since successful calls may change it too
(§7.5p3). Test the return value first, then read `errno` before calling
anything else.

**Example 10.5** (why fopen failed: errno and strerror). The program
opens a file that does not exist for reading, then tries to open its own
temporary directory for writing, and finally passes the missing file to
the course's `read_file_lines`.

```text
--- Example 10.5: why fopen failed: errno and strerror
fopen(missing, "r")   -> NULL, errno ENOENT: No such file or directory
fopen(directory, "w") -> NULL, errno EISDIR: Is a directory
read_file_lines(missing) returned -1
```

`ENOENT` ("error, no entry") and `EISDIR` are POSIX names. The messages
come from glibc and differ between systems, which is one reason programs
should branch on the `errno` value and only *print* the message. The
course's `read_file_lines` behaves as documented: it prints
"cannot open …: No such file or directory" on `stderr` (not quoted here,
because only `stdout` is checked) and returns −1, a value that cannot be
a line count, so the caller can tell failure from an empty file.

`perror(path)` (C11 §7.21.10.4) prints its argument, a colon and
`strerror(errno)` to `stderr`. Followed by `return -1`, it is the C
counterpart of letting Python's `FileNotFoundError` propagate, except that
in C nothing propagates unless you return it.

#### Exclusive Creation and Temporary Files

The old way to get a scratch file was `tmpnam` (C11 §7.21.4.4), which
returns a name that does not exist *now*, followed by `fopen(name, "w")`.
Between the two calls another process can create a file, or a symbolic
link to `/etc/passwd`, under that name, and the program writes through
it: a *time-of-check to time-of-use* (TOCTOU) race. With glibc the linker
warns whenever `tmpnam` is used.

Three safe alternatives exist. `tmpfile()` (C11 §7.21.4.3) creates an unnamed
binary file opened `"wb+"`, removed automatically when it is closed or the
program ends normally. POSIX `mkstemp(template)` replaces the trailing
`XXXXXX` with unique characters and creates and opens the file in one
atomic step, returning a descriptor that `fdopen` wraps in a stream. And
C11's `"wx"` fails if anything already exists under the name.

**Example 10.6** (tmpfile and mkstemp). The program writes three numbers
to a `tmpfile()`, rewinds, and reads them back with `fscanf`. Then it
calls `mkstemp` on a template in its temporary directory, checks that the
file exists and is empty, wraps the descriptor with `fdopen`, closes the
stream, and removes the file by name.

```text
--- Example 10.6: tmpfile and mkstemp
tmpfile: wrote and reread 3 numbers, sum 42
mkstemp: name keeps its length (yes), file exists, size 0
```

`tmpfile`'s file disappears at `fclose`; `mkstemp`'s is an ordinary
named file that the program must `remove`. The generated name differs on
every run, so it is not printed.

#### Exercises

**Exercise 10.4.** Predict the contents of a file holding `"old\n"` after
it is opened with `"r+"` and the program writes `"NEWER"`.

<details><summary>Answer</summary>

`"NEWER"`, five bytes. The write starts at position 0, overwrites the four
existing bytes `o`, `l`, `d`, `'\n'`, and then extends the file by one
byte. The newline is gone because it was overwritten.

</details>

**Exercise 10.5.** Find the bug.

```c
FILE *f = fopen(path, "r");
if (f == NULL) {
    printf("cannot open file\n");
    printf("reason: %s\n", strerror(errno));
}
```

<details><summary>Answer</summary>

The first `printf` may change `errno` (C11 §7.5p3 allows any library call to
set it, and a write to a closed or full `stdout` really does), so the
second line can report the wrong reason. Save `errno` in a local variable
immediately after the failed call, or print the reason in the first call.
A second bug: after the message, the code continues with `f == NULL`
instead of returning.

</details>

**Exercise 10.6.** A program checks with `access(path, F_OK)` that a file
does not exist and then opens it with `"w"`. Explain the race and give two
ways to remove it.

<details><summary>Answer</summary>

Between the check and the `fopen`, another process can create a file or
symbolic link at `path`; `"w"` then truncates and writes through it.
Remove the gap by making creation and the existence test one operation:
`fopen(path, "wx")` (C11), or POSIX `open(path, O_WRONLY | O_CREAT |
O_EXCL, 0600)` followed by `fdopen`. For scratch files, `mkstemp` or
`tmpfile` avoid choosing a name at all.

</details>

### 10.1.3 Closing Files and Owning Resources

Opening a file acquires two resources: a `FILE` object with its buffer in
the process's memory, and a descriptor in the kernel's table. `fclose`
releases both, and it does work of its own on the way.

#### fclose: Flush, Release, Report

`fclose(f)` (C11 §7.21.5.1) does three things. It *flushes* the stream:
any bytes still waiting in the buffer are handed to the operating system.
It closes the underlying descriptor. And it frees the `FILE` object and
its buffer. It returns 0 on success and `EOF` if any of this failed.
After `fclose` the pointer is dangling: §7.21.3p4 says the value of a
pointer to a `FILE` object is indeterminate after the file is closed, so
any further use, including a second `fclose`, is undefined behaviour,
exactly like using memory after `free` ([§7.2.2](07-dynamic-memory.md#722-the-classic-bugs)).

**Example 10.7** (the data reaches the file at fclose). The program opens
a file with `"w"`, writes the course's three lines with `fprintf`, and
asks the operating system for the file's size with POSIX `stat` before
and after `fclose`.

```text
--- Example 10.7: the data reaches the file at fclose
fprintf returned 90 bytes in all; on disk before fclose: 0, fclose returned 0, after: 90
```

Every `fprintf` reported success, yet before `fclose` the file was empty:
the 90 bytes (26 + 27 + 34 characters and three newlines) sat in the
stream's buffer, and `fclose` wrote them. A successful `fprintf` means
"accepted into the buffer", not "written to the file"
([§10.3](#103-buffering-and-the-path-to-the-disk)). Since `fclose` does
the real writing, it is also where a write error such as a full disk or
an exceeded size limit first appears (Example 10.21). The course's
`write_lines_to_file` ignores the results of `fclose` and `fprintf`, so it
would return `true` for a file that was never written; a careful version
checks both.

#### Who Closes the File

The rule for streams is the rule for `malloc` from [§7.2.1](07-dynamic-memory.md#721-ownership): every
resource has exactly one *owner*, the piece of code responsible for
releasing it. The simplest discipline is that the function that opens a
file also closes it, before it returns, on every path. The course's
functions follow it: each opens, uses and closes within one call. When a
function must hand an open stream to its caller (an `open_log()` that
returns `FILE *`), its documentation must say that ownership passes to
the caller, just as `my_strdup` from [Chapter 7](07-dynamic-memory.md#721-ownership) says that the caller must
`free` the result.

With several resources and several ways to fail, closing on every path
gets hard. The standard C pattern is the *single exit*: initialize every
handle to `NULL`, jump to one `cleanup` label on any failure, and release
whatever is non-`NULL` there. This is what Python's `with` and C++'s
destructors do automatically; in C you write it out.

```c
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
```

Note the asymmetry at the end. The result of closing the *input* file is
ignored, because nothing that was read can be lost by a failed close. The
result of closing the *output* file decides the status, because that
`fclose` writes the last buffered block.

**Example 10.8** (copy_file with a single cleanup path). The program
copies a 10,000-byte file, compares the copy byte for byte, and then asks
for a copy of a file that does not exist.

```text
--- Example 10.8: copy_file with a single cleanup path
copy_file(src, dst) = 0, copied 10000 bytes, identical: yes
copy_file(missing, dst) = -1, copied 0 bytes
```

The copy took three passes of the loop: two 4096-byte blocks and one of
1808. In the failing call the `goto` skipped everything and the cleanup
closed nothing, because both handles were still `NULL`. Note that
LeakSanitizer cannot catch a forgotten `fclose`: glibc keeps every open
stream on an internal list, so a leaked `FILE` is still reachable. A leaked stream also holds a kernel descriptor, and
a process may hold only so many (`RLIMIT_NOFILE`, commonly 1024 on
Linux). A server that leaks one stream per request runs for hours and
then fails every `fopen` with `EMFILE`, "Too many open files", while its
memory use looks normal.

#### Exercises

**Exercise 10.7.** Suppose the course's `demo_file_io` opened its text
file with `"a"` instead of `"w"`, and the final `remove(text_path)` were
deleted. How many lines would `read_file_lines` print on the second run
of the program?

<details><summary>Answer</summary>

Eight. The first run leaves four lines (three written, one appended).
The second run appends three more and then one more, and reads back all
eight. With `"w"` the file is truncated at each run, which is why the
course gets four lines every time even without the `remove`. The program
checks the arithmetic by appending four lines twice and finding the file
twice as long.

</details>

**Exercise 10.8.** Find the resource bug and fix it with the single-exit
pattern.

```c
long count_lines(const char *path)
{
    FILE *f = fopen(path, "r");
    if (f == NULL) return -1;
    char *buf = malloc(4096);
    if (buf == NULL) return -1;
    long n = 0;
    while (fgets(buf, 4096, f) != NULL) n++;
    free(buf);
    fclose(f);
    return n;
}
```

<details><summary>Answer</summary>

If `malloc` fails, the function returns without closing `f`. Fix: set
`long n = -1; char *buf = NULL;`, replace the early returns after `fopen`
by `goto cleanup`, and end with
`cleanup: free(buf); if (f) fclose(f); return n;` (`free(NULL)` is a
no-op). Set `n` to the count only after the loop finishes.

</details>

**Exercise 10.9.** Why does `copy_file` check `ferror(in)` after the loop?
What would go wrong without the check?

<details><summary>Answer</summary>

The loop ends when `fread` returns 0, which happens both at end of file
and on a read error (for example a disk error or a file on a network
share that disappears). Without `ferror` the function would report
success for a partial copy. With it, only a loop that ended at a genuine
end of file counts as success. [§10.2.3](#1023-reading-to-the-end-correctly) covers the two indicators.

</details>

## 10.2 Text I/O

Most files are text: CSV tables, configuration files, logs, source
code. Reading text correctly means handling the end-of-file signal, lines
longer than the buffer, and input that does not match the format.

### 10.2.1 Characters and Lines

The basic input functions read one character or one line, and each has
a trap.

#### fgetc and Why It Returns int

`fgetc(f)` (C11 §7.21.7.1) reads the next byte as an `unsigned char`,
converts it to `int`, and returns it, a value from 0 to 255. At end of
file, or on an error, it returns `EOF` instead. The return type has to be
`int`: there are 256 possible bytes plus one "no byte" signal, 257 values
in all, and `char` holds only 256. The macro `getc` is the same function,
possibly faster; `getchar()` is `getc(stdin)`.

The classic bug stores the result in a `char`:

```c
char ch;
while ((ch = fgetc(f)) != EOF)   /* wrong: ch cannot hold EOF distinctly */
    count++;
```

On x86-64 Linux `char` is signed, so the byte 0xFF (255) converts to
`(char)-1`. The conversion of an out-of-range value to a signed type is
implementation-defined (C11 §6.3.1.3p3), not undefined; GCC keeps the low
eight bits. Compared with `EOF`, `ch` is promoted back to `int` −1 and
the loop stops in the middle of the file.

**Example 10.9** (why fgetc returns int). The program writes the five
bytes `a b 0xFF c d` and counts them with an `int` loop and with the
`char` loop above.

```text
--- Example 10.9: why fgetc returns int
int c : 5 bytes counted
char c: 2 bytes counted (char is signed here)
```

The `char` loop stops at the third byte. UTF-8 text never contains
0xFF, so the bug sleeps until someone reads a binary file. On a platform where `char` is unsigned (ARM Linux,
for one) the opposite happens: `ch` is never equal to −1 and the loop
never ends (Exercise 10.10). The same `int` is also what the `<ctype.h>`
functions expect: `isspace(c)` is defined for `unsigned char` values and
`EOF` only (C11 §7.4p1), so passing a negative `char` to it is undefined.

#### fgets and the Line Buffer

`fgets(buf, n, f)` (C11 §7.21.7.2) reads characters into `buf` until it has
read `n − 1` of them, or has read a newline, or reaches end of file,
whichever comes first. It keeps the newline, appends `'\0'`, and returns
`buf`, or `NULL` if end of file came before any character. The size
argument makes it safe: it never writes more than `n` bytes. (Its
predecessor `gets` had no size argument, could not be used safely, and
was removed in C11.)

A line longer than the buffer is not an error. `fgets` returns the first
`n − 1` characters, *without* a newline, and the next call continues the
same line. The presence or absence of `'\n'` at the end of the buffer is
the only way to tell a complete line from a fragment.

**Example 10.10** (fgets with a small buffer). With `char buf[8]`, the
program reads a 28-byte line followed by `"OK\n"` and prints each piece.
It then applies `read_file_lines`'s newline-stripping idiom,
`buf[strcspn(buf, "\n")] = '\0'`, to strings with and without a newline.

```text
--- Example 10.10: fgets with a small buffer
call 1: "Files a"
call 2: "re stre"
call 3: "ams of "
call 4: "bytes.\n"  <- ends a line
call 5: "OK\n"  <- ends a line
strcspn strip: "no newline" (10), "with newline" (12)
```

Each call returned at most 7 characters, and only two ended a line. A
loop that counts calls, as `read_file_lines` does, would count five lines
instead of two; with its 256-byte buffer, a 300-character line counts
twice (Exercise 10.11). The `strcspn` idiom is safe either way: without a
newline, `strcspn` returns the whole length and the terminator is
overwritten with itself.

#### Lines of Any Length

When lines have no natural bound, read them into a buffer that grows. The
growth rule is the doubling of the course's `IntVector`
([§7.4.1](07-dynamic-memory.md#741-the-intvector)):
double the capacity when it is full, so that `n` characters cost `O(n)`
copying in total.

```c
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
```

The caller owns the result and must `free` it. POSIX provides the same
service as `getline(&buf, &cap, f)`, which reuses one buffer across calls.

**Example 10.11** (a line of any length). The program reads a file holding
a 1000-character line and the line `"short"`.

```text
--- Example 10.11: a line of any length
lines 2, lengths 1000 and 5, reallocations 6
```

1000 characters plus the terminator need a capacity of at least 1001.
Starting from 16, the capacities are 32, 64, 128, 256, 512 and 1024: six
doublings, since `16·2⁶ = 1024`. The number of reallocations grows as
`log₂(n/16)`, and the total bytes copied stay below `2n`.

#### Exercises

**Exercise 10.10.** On a platform where `char` is unsigned, what does the
`char` loop of Example 10.9 do?

<details><summary>Answer</summary>

`fgetc` returns `EOF` = −1 at end of file; storing it in an unsigned
`char` gives 255, which is promoted to `int` 255 and never equals −1. The
loop never ends, counting forever. Both behaviours are cured by declaring
`int c`.

</details>

**Exercise 10.11.** `read_file_lines` reads into `char buffer[256]`. What
does it print for a file holding one line of 300 characters? Fix it so
that it counts lines correctly.

<details><summary>Answer</summary>

The first `fgets` returns 255 characters without a newline, the second
the remaining 45 and the `'\n'`. The function prints two "lines" and
returns 2. To count correctly, increment the counter only when the buffer
ends with `'\n'` (or when end of file follows a fragment), or read with a
growing buffer such as `read_line` or POSIX `getline`.

</details>

**Exercise 10.12.** A file holds the three bytes `"a\nb"`. How many lines
does the Unix line counter `wc -l` report, and how many times does an
`fgets` loop run?

<details><summary>Answer</summary>

`wc` reports 1, because it counts newline characters. The `fgets` loop
runs twice, returning `"a\n"` and then `"b"`. POSIX defines a line as
ending in a newline, and C makes it implementation-defined whether the
last line of a text stream needs one (C11 §7.21.2p2), so well-behaved writers
always end a text file with `'\n'`.

</details>

**Exercise 10.13.** How many reallocations does `read_line` perform on a
line of 1,000,000 characters?

<details><summary>Answer</summary>

It needs a capacity of at least 1,000,001. `16·2¹⁵ = 524,288` is too
small and `16·2¹⁶ = 1,048,576` is enough, so 16 doublings.

</details>

### 10.2.2 Formatted Output and Input

The `printf` family writes values as text and the `scanf` family reads
them back. Only the writing side is safe for untrusted input.

#### fprintf and Its Return Value

`fprintf(f, format, ...)` (C11 §7.21.6.1) is `printf` with a stream argument.
It returns the number of bytes it produced, or a negative value on an
error. The sibling `snprintf(buf, size, ...)` writes into memory and
returns the number of bytes the *complete* output would need, even when
`size` is too small; called as `snprintf(NULL, 0, ...)` it measures the
output without writing anything, a standard way to size a buffer before
`malloc`.

**Example 10.12** (fprintf returns the bytes it produced). The program
writes one CSV record and compares three measures of its length.

```text
--- Example 10.12: fprintf returns the bytes it produced
fprintf returned 16, snprintf(NULL, 0, ...) says 16, ftell says 16
```

`"Alice,1001,3.85\n"` is 5 + 1 + 4 + 1 + 4 + 1 = 16 bytes, and all three
measures agree. A non-negative return only means the bytes reached the
buffer ([§10.3](#103-buffering-and-the-path-to-the-disk)).

#### fscanf and Its Traps

`fscanf(f, format, ...)` (C11 §7.21.6.2) returns the number of items it
*assigned*, or `EOF` if input ended before the first conversion. For
well-formed input it is the inverse of `fprintf`; on bad input it has
three problems. It stops at the first mismatch and leaves it unread, so
the next call starts mid-record. `%s` without a width writes
as many characters as the input has, a buffer overflow; always give the
width, `%31s` for a `char[32]`. And if a number is out of range for its
type, `%d` has undefined behaviour (§7.21.6.2p10): it cannot even report
the problem.

**Example 10.13** (fscanf counts conversions). The input holds three
records, the second with a bad id: `"Alice 1001 3.85"`, `"Bob x 3.42"`,
`"Carol 1003 3.90"`. The program calls `fscanf(f, "%31s %d %lf", ...)`
three times.

```text
--- Example 10.13: fscanf counts conversions
call 1 returned 3: Alice 1001 3.85
call 2 returned 1: name "Bob", then stopped; next unread char 'x'
call 3 returned 3: name "x", id 3, gpa 0.42  (out of step)
```

The second call assigned the name, failed on `x`, and returned 1. A loop
written `while (fscanf(...) == 3)` would stop there, silently ignoring
Carol. Worse, a loop that just continues makes the third call read `x` as
a name, the `3` of `3.42` as the id and `.42` as the gpa, and from there
every record is out of step. `fscanf` has no notion of lines: a newline
is whitespace like any other.

#### Read a Line, Then Parse It

The robust pattern separates the two jobs. Read one line with `fgets`,
so that a bad record cannot affect the next one, then parse its fields
with functions that report exactly what went wrong. `strtol` (C11 §7.22.1.4)
converts a string to `long`, stores in `*end` the address of the first
unconverted character, and on overflow returns `LONG_MAX` or `LONG_MIN`
and sets `errno` to `ERANGE`. `strtod` does the same for `double`. Three
checks cover every failure: `end == start` means no digits at all,
`*end != '\0'` means trailing garbage, and `errno == ERANGE` means out of
range.

```c
char *end;
errno = 0;
long id = strtol(id_s, &end, 10);
if (end == id_s || *end != '\0') return P_ID_SYNTAX;
if (errno == ERANGE || id < 0 || id > INT_MAX) return P_ID_RANGE;
```

**Example 10.14** (fgets, strtol and strtod). The function
`parse_student` splits a line into three fields with `strtok` and
validates each. The program feeds it six lines: a good one, a
non-numeric id, the id `99999999999999999999` (which exceeds
`LONG_MAX ≈ 9.2·10¹⁸`), a gpa `3.7abc`, a line with only two fields,
and another good one.

```text
--- Example 10.14: fgets, strtol and strtod
line 1: ok -> Student { name: Alice    id: 1001, gpa: 3.85 }
line 2: id not a number
line 3: id out of range
line 4: gpa not a number
line 5: missing field
line 6: ok -> Student { name: Frank    id: 1006, gpa: 3.60 }
```

Every bad line got its own diagnosis, and the last good line was still
read, because each line is parsed in isolation. Compilers and CSV
libraries work the same way: read a unit of input first, interpret it
second.

#### Exercises

**Exercise 10.14.** `char buf[8]; int n = snprintf(buf, sizeof buf,
"%d", 123456789);` What are `n` and `buf`?

<details><summary>Answer</summary>

`n` is 9, the length the complete output needs. `buf` holds the first 7
digits and a terminator, `"1234567"`. Truncation is detected by
`n >= sizeof buf`.

</details>

**Exercise 10.15.** What do `fscanf(f, "%d", &v)` return and store when
the input is `"  42abc"`, and what is the next character read?

<details><summary>Answer</summary>

It returns 1 and stores 42: `%d` skips leading whitespace and stops at
the first non-digit. The next `fgetc` returns `'a'`. Unlike `strtol` with
an `*end` check, `fscanf` gives no sign that `"42abc"` was not a clean
number.

</details>

**Exercise 10.16.** Why does `scanf("%s", name)` with `char name[32]`
have no safe use, and what is the fix?

<details><summary>Answer</summary>

`%s` reads a whole run of non-space characters, however long, and the
input decides its length. A 40-character word writes past the array
(undefined behaviour, and a classic exploit). Give the width, one less
than the array size: `%31s`. Better still, read the line with `fgets` and
parse it.

</details>

### 10.2.3 Reading to the End Correctly

A read fails for one of two reasons, end of file or an error, with the
same return value; two flags in the stream record which.

#### The while (!feof(f)) Bug

`feof(f)` (C11 §7.21.10.2) returns nonzero if the stream's *end-of-file
indicator* is set. The indicator is set by a read that *tried* to go past
the end, not by reaching the end. After reading the last line, the
indicator is still clear, because the read succeeded. The loop

```c
while (!feof(f)) {
    fgets(buf, sizeof buf, f);   /* result unchecked */
    process(buf);
}
```

therefore runs once more after the last line. In that extra iteration
`fgets` hits the end, returns `NULL`, and leaves `buf` unchanged
(C11 §7.21.7.2p3), so the last line is processed twice. (If the file is
empty, `buf` is processed while uninitialized.)

**Example 10.15** (the while (!feof(f)) bug). The program runs the wrong
loop and the right loop, `while (fgets(buf, sizeof buf, f) != NULL)`, on a
three-line file.

```text
--- Example 10.15: the while (!feof(f)) bug
wrong loop: [one] [two] [three] [three]  -> 4 iterations
right loop: [one] [two] [three]  -> 3 iterations
```

The rule: test the return value of the read itself. `feof` answers a
different question, *why* a read already failed, and belongs after the
loop. Python avoids the trap by design: `for line in f:` stops when a
read returns nothing.

#### End of File or Error?

The second flag is the *error indicator*, tested by `ferror(f)`
(C11 §7.21.10.3). After a read loop ends, exactly one of the two is normally
set: `feof` for a clean ending, `ferror` for an I/O failure.
`clearerr(f)` (§7.21.10.1) clears both. For `fread` (§7.21.8.1), which
returns the number of complete elements read, a count smaller than
requested is normal at the end of a file; only `ferror` turns it into an
error.

**Example 10.16** (end of file or error?). The program asks `fread` for
100 bytes from a 10-byte file. Then it calls `fgetc` on a stream opened
with `"w"`, which is not readable.

```text
--- Example 10.16: end of file or error?
fread(100) on a 10-byte file: returned 10, feof 1, ferror 0
fgetc on a "w" stream: returned EOF, feof 0, ferror 1, errno EBADF
after clearerr: ferror 0
```

Both reads came up short, for opposite reasons, and the flags tell them
apart. `EBADF` ("bad file descriptor") comes from the kernel, which
refuses to read a descriptor opened for writing only.

#### End of File Is Sticky

Once the end-of-file indicator is set, C11 requires every further read
to return `EOF` until something clears it (C11 §7.21.7.1p3), even if the file
has grown in the meantime. `clearerr`, `fseek` and `rewind` clear it.
This matters for programs that follow a growing log file, like
`tail -f`.

**Example 10.17** (end-of-file is sticky). A reader consumes a one-line
file and hits the end. A second stream then appends `"second\n"` and
closes. The reader tries again, calls `clearerr`, and tries once more.

```text
--- Example 10.17: end-of-file is sticky
read 1 line; another writer appends; fgets now returns NULL (EOF indicator still set)
after clearerr: "second"
```

The new line was in the file, but the indicator hid it until
`clearerr`. glibc before 2.28 broke this rule and read the new data, so
code that relied on that broke when glibc was fixed.

#### Exercises

**Exercise 10.17.** Rewrite the wrong loop of Example 10.15 so that it
reads each line once and reports a read error if one occurred.

<details><summary>Answer</summary>

```c
while (fgets(buf, sizeof buf, f) != NULL)
    process(buf);
if (ferror(f))
    fprintf(stderr, "read error\n");
```

The loop tests the read; `feof`/`ferror` after it explain why it stopped.

</details>

**Exercise 10.18.** Why does `fread(out, sizeof *out, max, f)` returning
fewer than `max` not by itself mean an error?

<details><summary>Answer</summary>

The file may simply hold fewer than `max` records: a short count at end
of file is the normal way to learn how many there were, and it is how
`load_students_binary` reports the number loaded. Only `ferror(f)` being
set means a real I/O error. A count of 0 with `feof` set means the file
had no (complete) records.

</details>

**Exercise 10.19.** A program reads a file with `fgetc`, hits end of
file, then calls `fseek(f, 0, SEEK_SET)` and reads again. Does it see
the data a second time? Why?

<details><summary>Answer</summary>

Yes. A successful `fseek` clears the end-of-file indicator
(C11 §7.21.9.2p5) and moves the position back to the start, so the next read
returns the first byte again. `rewind(f)` does the same and also clears
the error indicator.

</details>

## 10.3 Buffering and the Path to the Disk

Between `fprintf` and the disk, a byte passes through the stream's
buffer in your process, the kernel's *page cache*, and the device. Each
hand-over is a point where a crash can lose data or an error can appear
long after the call that caused it.

### 10.3.1 The stdio Buffer

A `FILE` collects bytes in a buffer and hands them to the kernel in
blocks, with one `write(2)` *system call* per block. A system call is a
request from a program to the kernel; it costs hundreds of nanoseconds to
microseconds, far more than copying a few bytes in memory. Buffering is
the reason that writing a file one character at a time with `fputc` is
fast.

#### Full, Line and No Buffering

C11 §7.21.3p3 defines three modes, describing what is *intended* to
happen: a *fully buffered* stream transmits bytes when the buffer fills,
a *line buffered* stream also at each newline, and an *unbuffered* stream
as soon as possible. Every stream also transmits on `fflush` (§7.21.5.2)
and `fclose`. `setvbuf(f, buf, mode, size)` (§7.21.5.6) chooses the mode
(`_IOFBF`, `_IOLBF`, `_IONBF`) and optionally supplies the buffer; it must
be called before any other operation on the stream.

The standard says only that `stderr` is *not fully
buffered*, and that `stdin` and `stdout` are fully buffered if and only
if they do not refer to an interactive device (C11 §7.21.3p7). glibc fills in
the rest: files and pipes are fully buffered with a buffer the size of
the file system's block (`st_blksize`, usually 4096 bytes), `stdout` on a
terminal is line buffered, and `stderr` is unbuffered. The often-quoted
rule "line buffered for terminals, unbuffered `stderr`" is glibc's
behaviour, not C's. The course's `theory_examples.c` calls
`setvbuf(stdout, NULL, _IOLBF, 0)` at the start of `main`, so that its
output reaches a CI log line by line, even when a test hangs.

**Example 10.18** (full, line and no buffering). The program writes 200
bytes with `fputc`, one at a time, a newline every 20th byte, into a
`tmpfile()` set to each mode in turn. After every `fputc` it asks the
kernel for the file's size with POSIX `fstat`; each change of size is one
`write(2)`.

```text
--- Example 10.18: full, line and no buffering
_IOFBF, 64-byte buffer:   4 writes (first after 64 bytes)
_IOLBF, 64-byte buffer:  10 writes (first after 20 bytes)
_IONBF               : 200 writes (first after 1 bytes)
```

The fully buffered stream wrote three full 64-byte blocks and the last 8
bytes at the final `fflush`: `⌊200/64⌋ + 1 = 4` writes. The line-buffered
stream wrote once per 20-byte line, and the unbuffered one once per byte.
The picture is a mail carrier: unbuffered delivers every letter as it is
written, line buffering delivers each finished page, and full buffering
waits for a full bag. A buffer passed to `setvbuf` must outlive the
stream; an automatic array in a function that returns before the
`fclose` is a dangling buffer (Exercise 10.20).

#### Why a Crash Loses Output

Buffered bytes exist only in the process's memory. If the process ends
without flushing, they are gone. Returning from `main` or calling
`exit` closes all open streams and so flushes them (C11 §7.21.3p5,
§7.22.4.4). Any other ending, a crash, a `kill -9`, `abort`, or
`_Exit`, need not flush (§7.22.4.5 makes it implementation-defined for
`_Exit`, and glibc does not flush).

**Example 10.19** (a crash loses the buffer). The program creates a child
process with POSIX `fork`. The child opens a file, writes a 30-byte line
with `fputs`, and ends, once with `exit(0)` and once with `_Exit(0)`,
which stands in for a crash. The parent then measures the file.

```text
--- Example 10.19: a crash loses the buffer
child ends with exit(0):  file holds 30 bytes
child ends with _Exit(0): file holds 0 bytes
```

The line written before `_Exit` vanished, although `fputs` reported
success; this is why debug messages belong on the unbuffered `stderr`.
The example also shows a related trap: the parent must `fflush(stdout)`
before `fork`, because the child inherits a copy of the parent's
unflushed buffer and would print it a second time at its own `exit`.

#### The Cost of a Flush

Since every `fflush` with pending data is one system call, flushing too
often is slow. THEORY's Exercise 3 asks for the cost of `fflush` after
every line of 10⁵ lines against a single flush at the end; `strace -c`
counts the system calls of a real run.

**Example 10.20** (flushing every line against once). The program writes
100,000 lines of the form `"line 00042\n"`, 11 bytes each, with a 4096-byte
buffer, and counts writes by watching the file size, as in Example 10.18.

```text
--- Example 10.20: flushing every line against once
fflush per line:  100000 write(2) calls for 1100000 bytes
fflush at end:       269 write(2) calls for 1100000 bytes
```

Without per-line flushes the 1,100,000 bytes go out in
`⌈1100000/4096⌉ = 269` calls (268 full blocks and a partial one), 372
times fewer. Flush when someone is waiting for the data, such as a prompt
or a progress line, and leave the rest to the buffer.

#### Exercises

**Exercise 10.20.** Find the bug.

```c
FILE *open_log(const char *path)
{
    char buf[BUFSIZ];
    FILE *f = fopen(path, "a");
    if (f != NULL) setvbuf(f, buf, _IOFBF, sizeof buf);
    return f;
}
```

<details><summary>Answer</summary>

`buf` is an automatic array that ends its lifetime when `open_log`
returns, but the stream keeps using it as its buffer. Every later write
through the returned stream writes into dead stack memory, which is
undefined behaviour. The standard warns that the buffer must have a
lifetime at least as long as the open stream (C11 §7.21.5.6). Pass `NULL` to
let the library allocate the buffer, or use a `static` array.

</details>

**Exercise 10.21.** With a 64-byte fully buffered stream, how many writes
does the program of Example 10.18 make for 1000 bytes?

<details><summary>Answer</summary>

`⌊1000/64⌋ = 15` automatic writes of a full buffer (960 bytes), plus one
at the final flush for the remaining 40 bytes: 16 in all. The program
checks this count.

</details>

**Exercise 10.22.** Example 10.20 sets a 4096-byte buffer. How many
writes would the "flush at end" run make with a buffer of `BUFSIZ` bytes?
How would you confirm the count with `strace -c` on a real run?

<details><summary>Answer</summary>

`⌈1100000/8192⌉ = 135` writes with glibc's `BUFSIZ` of 8192. Run
`strace -c -e trace=write ./prog`; the summary table lists the number of
`write` calls. Without `setvbuf`, glibc uses the file system's block
size, usually 4096, giving 269.

</details>

### 10.3.2 Errors, Durability and Positioning

The buffer also delays errors, and the kernel is not yet the disk. This
section follows the data to the end of its path, then moves around in a
file.

#### Errors That Surface Late

Because `fwrite` and `fprintf` usually only copy into the buffer, they
succeed even when the disk is full. The `write(2)` that fails happens
later, in a flush, often inside `fclose`, so ignoring `fclose`'s result
ignores exactly the error that matters. THEORY's test sketch checks this by writing to `/dev/full`,
a Linux device on which every write fails with `ENOSPC`.

**Example 10.21** (an error that surfaces only at fclose). To produce a
real write error inside its own temporary directory, the program lowers
its file-size limit to 100 bytes with POSIX `setrlimit(RLIMIT_FSIZE, …)`
and ignores the `SIGXFSZ` signal that the kernel would otherwise send.
It then writes 150 bytes with one `fwrite` and closes the stream, and
restores the limit.

```text
--- Example 10.21: an error that surfaces only at fclose
fwrite returned 150 (all of it); fclose returned -1, errno EFBIG: File too large
the file holds 100 of the 150 bytes
```

`fwrite` reported complete success. Only `fclose`, whose flush hit the
limit, returned `EOF` with `errno` set to `EFBIG`; a program that ignored
it would believe it had saved a file that is a third short.

#### The Page Cache, fsync and Atomic Replacement

When `write(2)` returns, the bytes are in the kernel's *page cache*, the
memory where it keeps recent file data. Other programs see them at once,
but the device gets them later, typically within 30 seconds on Linux; a
power cut before then loses them, even after `fclose`. POSIX `fsync(fd)`
blocks until the data is on the device. C itself knows nothing of disks.

| Call | Moves data from | to | Survives |
|---|---|---|---|
| `fwrite`, `fprintf` | your variables | stdio buffer | nothing |
| `fflush`, `fclose` | stdio buffer | kernel page cache | a crash of the program |
| `fsync` | page cache | storage device | a crash of the machine |

A program that overwrites its settings file in place and crashes
halfway leaves a file that is neither old nor new. The remedy writes a
temporary file *in the same directory*, flushes and `fsync`s it, and
renames it over the old one. On POSIX, `rename` (C11 §7.21.4.2, with stronger
atomicity guaranteed by POSIX) replaces the target in one step: any
reader sees either the complete old file or the complete new one.

```c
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
```

**Example 10.22** (save, fsync, rename). The program creates a file
holding `"version 1\n"`, replaces it with `save_atomically`, and checks
the result and that no temporary file is left.

```text
--- Example 10.22: save, fsync, rename
save_atomically: true; file now "version 2\n"; temporary left behind: no
```

Editors and databases use this sequence; for full crash safety the
directory is also `fsync`ed after the rename (Exercise 10.24).

#### Random Access and Update Mode

A stream's file position can be moved. `ftell(f)` (C11 §7.21.9.4) returns the
current position, `fseek(f, offset, whence)` (§7.21.9.2) sets it relative
to the start (`SEEK_SET`), the current position (`SEEK_CUR`) or the end
(`SEEK_END`), and `rewind(f)` (§7.21.9.5) returns to the start and clears
the error indicator. On a binary stream positions are byte counts, so
fixed-size records support random access: record `k` of size `s` starts
at byte `k·s`, like element `k` of an array ([Chapter 3](03-arrays-strings.md#311-declaring-initializing-and-indexing)). On a text stream
the standard only promises that a value returned by `ftell` can be passed
back to `fseek` (§7.21.9.2p4); on POSIX it is the byte offset anyway.
For files beyond 2 GiB on systems with a 32-bit `long`, POSIX offers
`fseeko` and `ftello` with the type `off_t`.

The update modes (`"r+"`, `"w+"`, `"a+"`, and `tmpfile`'s `"wb+"`) allow
both reading and writing, under one rule from C11 §7.21.5.3p7: output must not
be directly followed by input without an intervening `fflush` or
positioning call, and input must not be directly followed by output
without a positioning call, unless the input reached end of file.
Breaking it is undefined behaviour. The reason is the single buffer:
after a read it holds data read ahead from the file, and a write into it
would be mixed up with that data.

**Example 10.23** (random access and an in-place update). The program
writes the squares 0², 1², …, 99² as 4-byte `int32_t` values to a
`tmpfile()`, reads record 37 with `fseek`, steps back with
`fseek(f, -4, SEEK_CUR)` and overwrites it with its negative, seeks to
the end, and reads records 36 to 38.

```text
--- Example 10.23: random access and an in-place update
file 400 bytes; record 37 = 1369, position after reading it 152
after the update records 36..38 are 1296 -1369 1444; file still 400 bytes
```

Record 37 starts at byte `37·4 = 148`, so after reading it the position
is 152. The two middle `fseek` calls are the ones C11 §7.21.5.3p7 requires,
and the update replaced four bytes in place, as in the `"r+"` row of
Example 10.4. The records use the host's byte order, a restriction
[§10.4](#104-binary-files-and-portable-formats) removes.

#### Exercises

**Exercise 10.23.** THEORY's test sketch writes to `/dev/full` and
expects `ENOSPC`. Why must the test check `fflush` or `fclose`, and not
just the `fprintf`?

<details><summary>Answer</summary>

A short `fprintf` only fills the buffer and succeeds; no `write(2)`
happens until the buffer is flushed. The `ENOSPC` from `/dev/full` is
reported by the call that flushes, which is `fflush` or `fclose` (or a
later `fprintf` that happens to fill the buffer). Example 10.21 shows
the same pattern with `EFBIG`.

</details>

**Exercise 10.24.** Why must `save_atomically`'s temporary file be in the
same directory as the target? What can still be lost after `rename`
returns, and how is it prevented?

<details><summary>Answer</summary>

`rename` is atomic only within one file system; across file systems it
fails with `EXDEV`, and a copy-then-delete is not atomic. The same
directory guarantees the same file system. After `rename` the new
directory entry may still be only in the page cache; a power cut can
bring back the old name. Opening the directory and calling `fsync` on its
descriptor makes the rename durable.

</details>

**Exercise 10.25.** In the file of Example 10.23, at which byte offset
does record 99 start and what value does it hold? What is wrong with
calling `fread` directly after `fwrite` on an update stream?

<details><summary>Answer</summary>

At `99·4 = 396`, holding `99² = 9801`; it ends at byte 400, the file
size. Reading directly after writing, without an `fflush` or `fseek`
between them, is undefined behaviour (C11 §7.21.5.3p7); in practice the read
may return stale buffer contents or data from the wrong position.

</details>

## 10.4 Binary Files and Portable Formats

Binary files store values as bytes, which is compact and fast, but
raises a question that text answers automatically: which bytes, in which
order? This sub chapter shows what goes wrong when the answer is
"whatever the struct looks like in memory", and how to define every byte
instead.

### 10.4.1 What a Struct Dump Contains

`fwrite(ptr, size, n, f)` (C11 §7.21.8.2) copies `n·size` bytes from memory
to the stream; `fread` (§7.21.8.1) copies them back. Both return the
number of *complete elements* transferred.

#### The Course's Binary Round Trip

The course's `save_students_binary` writes an array of `Student` (Chapter
6: `char name[32]`, `int id`, `double gpa`) with a single call,
`fwrite(students, sizeof *students, count, f)`, and
`load_students_binary` reads it back with `fread(out, sizeof *out, max,
f)`, returning the number of records delivered.

**Example 10.24** (the course's binary round trip). The program saves
the course's two students to a file in its temporary directory, measures
the file, and loads it into an array of eight.

```text
--- Example 10.24: the course's binary round trip
saved: true, file 96 bytes, loaded 2 students:
  Student { name: Alice    id: 1001, gpa: 3.85 }
  Student { name: Bob      id: 1002, gpa: 3.42 }
```

The file is exactly `2 × sizeof(Student) = 2 × 48 = 96` bytes, and
`fread`'s short count (2 of 8) told the loader how many records there
were. On one machine this works. The rest of this section is about what
those 96 bytes are.

#### Padding, Endianness and Stale Bytes

A raw struct dump is an *ABI* (application binary interface), not a
format: it records the compiler's and processor's layout choices. *Byte
order*: x86-64 is *little-endian*, storing the least significant byte
first, while some processors and most Internet protocols are
*big-endian*. *Padding*: `double` must be
8-byte aligned on x86-64 (`_Alignof(double) == 8`), so after the 4-byte
`id` at offset 32 the compiler inserts 4 unnamed bytes to put `gpa` at
offset 40 ([§6.2.1](06-structs-enums-unions.md#621-alignment)). *Sizes*: `int` is 32 bits here, but C only
promises 16.

Padding carries a further risk. By C11 §6.2.6.1p6 padding bytes take
*unspecified values* whenever a value is stored in the struct or a
member. In an automatic `Student` filled in field by field, they
typically hold old stack contents, perhaps part of a password or a
pointer, and `fwrite` copies them into the file. The CERT C rule DCL39-C ("avoid information leakage when passing a
structure across a trust boundary") exists for this leak.

**Example 10.25** (what a Student dump contains). Following
`theory_examples.c`, the program zeroes a `Student` with `memset`, fills
in Alice, writes it to a `tmpfile()` with `fwrite`, reads the raw bytes
back and prints them by region.

```text
--- Example 10.25: what a Student dump contains
sizeof(Student) = 48; offsets: name 0, id 32, gpa 40
fwrite wrote 48 bytes
bytes  0..7 : 41 6c 69 63 65 00 00 00   ("Alice" and its NUL)
bytes 32..35: e9 03 00 00               (id = 1001 = 0x3e9, little-endian)
bytes 36..39: 00 00 00 00               (padding)
bytes 40..47: cd cc cc cc cc cc 0e 40   (gpa 3.85)
this machine is little-endian
```

`1001 = 3·256 + 233 = 0x3e9`, stored low byte first as `e9 03 00 00`. A
big-endian machine reading this file would see `0xe9030000`, about 3.9
billion. Bytes 36 to 39 are padding and are zero here only because of
the `memset`. Strictly, even that is not guaranteed: by C11 §6.2.6.1p6 the
later stores to the members may leave the padding with unspecified
values, so THEORY's remark that the `memset` makes the padding
"deterministic" holds for GCC in practice, not by the standard. The only
reliable fix is not to write padding at all, which [§10.4.2](#1042-an-explicit-wire-format) does.

#### Partial Records and Truncated Files

`fread` counts complete elements only. If the file ends in the middle of
a record, the partial record is not counted and its contents in memory
are indeterminate (C11 §7.21.8.1p2). A file can be cut short by a writer that
crashed, a full disk or an exceeded size limit (Example 10.21), or an
interrupted download.

**Example 10.26** (a truncated file). The program saves two students (96
bytes), copies only the first 70 bytes to a second file, as if the writer
had died mid-record, and loads it with the course's function and with a
direct `fread`.

```text
--- Example 10.26: a truncated file
70-byte file: load_students_binary returned 1; fread: 1, feof 1, ferror 0
```

`⌊70/48⌋ = 1` complete record; Alice is intact and the 22 bytes of Bob
are dropped. Nothing distinguishes this truncated file from a genuine
one-student file; a header with a record count would (Example 10.29).

#### Exercises

**Exercise 10.26.** A file written by `save_students_binary` on a
big-endian machine with 4-byte alignment for `double` is read by
`load_students_binary` on x86-64. What does the loader report, and what
can it detect?

<details><summary>Answer</summary>

On that machine `Student` is 44 bytes with `gpa` at offset 36, so two
records make 88 bytes. The x86-64 loader reads 48-byte records: it
returns 1, with `id` byte-swapped, `gpa` assembled from the wrong bytes,
and a partial second record ignored. It detects nothing, because a raw
dump contains no description of its own layout.

</details>

**Exercise 10.27.** What are `sizeof` and the member offsets of
`struct { char c; double d; int i; }` on the book's platform? Reorder
the members to minimize the size.

<details><summary>Answer</summary>

`c` at 0, 7 bytes of padding, `d` at 8, `i` at 16, then 4 bytes of
trailing padding so that arrays keep `d` aligned: 24 bytes. Ordered
largest first, `{ double d; int i; char c; }` puts `i` at 8 and `c` at
12 and pads to 16 bytes.

</details>

**Exercise 10.28.** How large is a file of 1000 students as a raw dump,
as 44-byte wire records, and in the headed format of Example 10.29?

<details><summary>Answer</summary>

`1000 × 48 = 48,000` bytes raw; `1000 × 44 = 44,000` bytes of wire
records; `12 + 44,000 = 44,012` bytes with the 12-byte header. Removing
the padding saves 8.3%.

</details>

### 10.4.2 An Explicit Wire Format

A *wire format* specifies every byte, independent of any machine.
THEORY's format stores a `Student` in 44 bytes: the 32-byte name, `id` as
an unsigned 32-bit little-endian integer, and the 64 bits of `gpa`'s IEEE
754 representation, also little-endian. No padding, no host-dependent
sizes, no stale bytes.

#### Encoding Values with Shifts

To write an integer in a chosen byte order regardless of the host's, take
it apart with shifts, which act on *values*, not on memory:

```c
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
```

`v >> 8i` moves byte `i` to the bottom and the conversion keeps its 8
bits. Shifts are defined on values, not on memory, so the same code gives
the same bytes on every machine. The decoder's cast to `uint32_t`
matters (Exercise 10.30). A `double` is copied into a `uint64_t` with
`memcpy`, the defined way to read an object's representation (a pointer
cast would break the aliasing rules of
[§6.4.2](06-structs-enums-unions.md#642-effective-type-and-strict-aliasing);
[§6.4.3](06-structs-enums-unions.md#643-legal-type-punning) lists the
legal routes), and that integer is written with the 64-bit version.

**Example 10.27** (integers and doubles byte by byte). The program
encodes 1001 in both byte orders and decodes them, compares with the
host's own representation, and takes 3.85 apart into its IEEE 754
fields.

```text
--- Example 10.27: integers and doubles byte by byte
1001 little-endian: e9 03 00 00
1001 big-endian:    00 00 03 e9
memcpy on this host: e9 03 00 00
decoded: 1001 and 1001
3.85 = 0x400ecccccccccccd: sign 0, exponent 1024 (2^1), fraction 0xecccccccccccd
little-endian bytes: cd cc cc cc cc cc 0e 40
decoded 3.8500000000000001, bit-identical: yes
```

The host's `memcpy` bytes match the little-endian line; on a big-endian
host they would match the other one, while `put_u32_le`'s output would
not change. For 3.85 = 1.925·2¹ the biased exponent is `1 + 1023 = 1024`
and the fraction is 0.925 rounded to 52 bits ([§1.2.3](01-fundamentals.md#123-floating-point-types)); the program
rebuilds 3.85 from the fields. The round trip is bit-exact, which text
with too few digits is not (Example 10.30).

#### The 44-Byte Record and Its Golden Bytes

`student_encode` from `theory_examples.c` combines the pieces:

```c
static void student_encode(const Student *s, unsigned char out[WIRE_STUDENT])
{
    memcpy(out, s->name, 32);
    put_u32_le(out + 32, (uint32_t)s->id);
    uint64_t bits;
    memcpy(&bits, &s->gpa, sizeof bits);
    put_u64_le(out + 36, bits);
}
```

`student_decode` reverses it, starting from a `memset` of the output
struct. Two tests from THEORY's sketch pin the format down. A
*round-trip* test checks `decode(encode(x)) == x`. A *golden-bytes* test
compares `encode(alice)` with 44 bytes written out by hand in the test
source, a *test vector*; it fails if anyone ever changes the encoding,
even consistently on both sides, which a round-trip test cannot notice.

**Example 10.28** (the 44-byte record and its golden bytes). The program
encodes Alice, writes the record to a `tmpfile()`, reads it back,
compares it with the golden vector `ALICE_GOLDEN`, and decodes it.

```text
--- Example 10.28: the 44-byte record and its golden bytes
record: 44 bytes on disk (struct: 48)
bytes 32..43: e9 03 00 00 cd cc cc cc cc cc 0e 40
matches golden vector: yes; decoded: Student { name: Alice    id: 1001, gpa: 3.85 }
```

The record is the struct minus its 4 padding bytes, and the decoded
struct compares equal to the original with `memcmp`. Protocol buffers,
CBOR (Bormann and Hoffman 2020) and the formats of HDF5 and NetCDF are
industrial versions of the same idea, adding variable-length fields and
type tags.

#### A Header, and Validating Untrusted Input

A file format needs more than records. THEORY's Exercise 1 asks for a
header with a *magic number*, a fixed byte sequence that identifies the
file type (PNG files start with `89 50 4e 47`, ELF executables with
`7f 45 4c 46`); a *version*, so that later programs can tell old files
from new; and a *record count*. The program uses a 12-byte header: the
four bytes `"CSTU"`, a 16-bit version (1), a 16-bit reserved field (0)
and a 32-bit count, all little-endian.

The loader must treat the file as *untrusted*: it may be corrupt,
truncated or deliberately malicious. Each field is checked before it is
used. The magic must match; the version must be one the loader
understands; the count, multiplied by 44 *in 64-bit arithmetic*, must not
exceed the bytes that follow the header; every name must contain a
`'\0'` within its 32 bytes, or later string functions would read past
it; and `gpa` must be finite.

**Example 10.29** (a header, and rejecting corrupt files). The program
saves the two students in the headed format and loads them back, then
makes copies with one defect each and loads those.

```text
--- Example 10.29: a header, and rejecting corrupt files
saved: true; file 100 bytes = 12 header + 2 x 44
header: 43 53 54 55 01 00 00 00 02 00 00 00  ("CSTU", version 1, reserved 0, count 2)
load: ok, 2 records; Student { name: Bob      id: 1002, gpa: 3.42 }
loading corrupted copies:
intact file           (100 bytes) -> ok
first byte changed    (100 bytes) -> bad magic
version set to 2      (100 bytes) -> unsupported version
count set to 1000000  (100 bytes) -> count exceeds file size
last 10 bytes cut     ( 90 bytes) -> count exceeds file size
name filled with 'A'  (100 bytes) -> name not terminated
gpa set to NaN        (100 bytes) -> gpa not finite
```

Each defect was caught by its own check before any bad value reached the
caller. The truncated file, which the raw format silently accepted, is
now detected: the header promises two records and only 78 bytes follow.
The count of a million is rejected before anything is read or allocated
for it.

#### Text Formats and Self-Describing Data

Text formats such as CSV trade size and speed for readability, and they
are portable for free, since a digit string has no byte order. They can
also be exact: 17 significant decimal digits identify every `double`
uniquely (`DBL_DECIMAL_DIG` = 17, C11 §5.2.4.2.2), so `printf("%.17g")`
followed by `strtod` round-trips exactly, while the default `%g` keeps
only 6.

**Example 10.30** (text that round-trips a double). The program prints
`0.1 + 0.2` with `%g` and `%.17g`, reads each back with `strtod`, and
writes the two students as CSV with `%.17g`.

```text
--- Example 10.30: text that round-trips a double
x = 0.1 + 0.2
%g    -> 0.3                  reads back equal: no
%.17g -> 0.30000000000000004  reads back equal: yes
CSV with %.17g: 58 bytes for 2 students, gpa exact after reading back: yes
```

`0.1 + 0.2` is not the double nearest 0.3 ([§1.5.1](01-fundamentals.md#151-the-rounding-model)), and `%g` hides the
difference, so the value read back is a different number. With 17 digits
the CSV is exact and, at 58 bytes, smaller than the 100-byte binary file,
because the names are short. Large scientific formats take a third way.
HDF5 and NetCDF are binary for speed, but store a *self-describing*
header that records the name, type, byte order and shape of every
dataset. A reader needs no outside knowledge of the layout, which is why
simulation output written decades ago is still readable today.

#### Exercises

**Exercise 10.29.** Give the four bytes of `put_u32_le` for
`(uint32_t)-1` and for `0x12345678`, and the 64-bit pattern of `-2.0`.

<details><summary>Answer</summary>

`ff ff ff ff` and `78 56 34 12`. `-2.0 = −1.0·2¹`: sign 1, biased
exponent 1024 = `0x400`, fraction 0, so the pattern is
`0xc000000000000000`, stored little-endian as `00 00 00 00 00 00 00 c0`.
Decoding `ff ff ff ff` and converting to `int` gives −1 on GCC, but the
conversion is implementation-defined (C11 §6.3.1.3p3).

</details>

**Exercise 10.30.** Why does `get_u32_le` write `(uint32_t)p[i] << (8 * i)`
instead of `p[i] << (8 * i)`?

<details><summary>Answer</summary>

`p[i]` is an `unsigned char`, which the integer promotions turn into a
signed `int`. For `i = 3` and a byte of 0x80 or more, the shift by 24
produces a value above `INT_MAX`, and left-shifting a signed value into
an unrepresentable result is undefined behaviour (C11 §6.5.7p4). Converting
to `uint32_t` first makes the shift unsigned and well-defined.

</details>

**Exercise 10.31.** What is the largest file the headed format can
describe? Why must the loader compute `count × 44` in 64 bits? Find a
count for which the 32-bit product is tiny.

<details><summary>Answer</summary>

The count is a `uint32_t`, so at most `2³² − 1` records:
`12 + 44 × 4,294,967,295 = 188,978,560,992` bytes, about 189 GB. In
32-bit unsigned arithmetic the product wraps modulo 2³². For
`count = 97,612,894` the true product is `4,294,967,336 = 2³² + 40`, so a
32-bit check would compare 40 bytes against the file size and accept a
file that claims 97 million records.

</details>

**Exercise 10.32.** What does `printf("%.17g", 3.85)` print? Why does
`%.2f` nevertheless round-trip 3.85 exactly, while 15 digits do not
round-trip `0.1 + 0.2`?

<details><summary>Answer</summary>

`3.8500000000000001`. The string `"3.85"` converts to the double nearest
3.85, which is the value that was printed, so the two-digit text reads
back to the same bits. `0.1 + 0.2` is not the double nearest any short
decimal: `%.15g` prints `0.3`, which reads back as the double nearest
0.3, a different number. Only `%.17g` guarantees a round trip for every
double.

</details>

## Further reading

- B. W. Kernighan and D. M. Ritchie, *The C Programming Language*, 2nd
  ed., Prentice Hall, 1988.
- ISO/IEC 9899:2011, *Information technology — Programming languages —
  C*, International Organization for Standardization, 2011.
- P. J. Plauger, *The Standard C Library*, Prentice Hall, 1992.
- W. R. Stevens and S. A. Rago, *Advanced Programming in the UNIX
  Environment*, 3rd ed., Addison-Wesley, 2013.
- M. Kerrisk, *The Linux Programming Interface*, No Starch Press, 2010.
- R. C. Seacord, *Effective C: An Introduction to Professional C
  Programming*, 2nd ed., No Starch Press, 2024.
- R. C. Seacord, *The CERT C Coding Standard*, 2nd ed., Addison-Wesley,
  2014.
- T. S. Pillai, V. Chidambaram, R. Alagappan, S. Al-Kiswany, A. C.
  Arpaci-Dusseau and R. H. Arpaci-Dusseau, *All File Systems Are Not
  Created Equal: On the Complexity of Crafting Crash-Consistent
  Applications*, USENIX OSDI, 2014.
- C. Bormann and P. Hoffman, *Concise Binary Object Representation
  (CBOR)*, RFC 8949, IETF, 2020.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
