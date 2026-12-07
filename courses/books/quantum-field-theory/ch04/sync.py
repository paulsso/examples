"""Replace each ```text block of the chapter with the program's current output for that example."""
import re, subprocess, sys, os
chap, prog = sys.argv[1], sys.argv[2]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
out = subprocess.run([os.path.expanduser("~/.venvs/examples/bin/python3"), prog], capture_output=True, text=True, env=env,
                     cwd=os.path.dirname(prog)).stdout
blocks = {}
for chunk in out.split("\n\n"):
    m = re.match(r"--- Example (4\.\d+):", chunk.strip("\n"))
    if m:
        blocks[m.group(1)] = chunk.strip("\n")
s = open(chap).read()
def rep(m):
    body = m.group(1)
    k = re.match(r"--- Example (4\.\d+):", body)
    if not k:
        print("non-example text block!", body[:50]); return m.group(0)
    return "```text\n" + blocks[k.group(1)] + "\n```"
s2 = re.sub(r"```text\n(.*?)\n```", rep, s, flags=re.S)
open(chap, "w").write(s2)
print("synced", len(re.findall(r"```text", s2)), "blocks")
