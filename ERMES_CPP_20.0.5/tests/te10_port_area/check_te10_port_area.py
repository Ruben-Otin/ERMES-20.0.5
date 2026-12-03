"""Wall loss of a WR-90 guide from S21, on ports whose triangles have different areas. See README.txt.

python check_te10_port_area.py <path to the ERMES executable>
Exit status: 0 if the error of alpha is below 0.1 %, 1 if it is not or if ERMES fails.
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

ALPHA = 0.341324   # Np/m, see README.txt
LENGTH = 0.1       # m
LIMIT = 0.1        # %


def abs_S21(exe, case, tmp):
    folder = os.path.join(tmp, case)
    os.mkdir(folder)
    for source in ("common", case):
        source = os.path.join(os.path.dirname(os.path.abspath(__file__)), source)
        for name in os.listdir(source):
            shutil.copy(os.path.join(source, name), folder)
    for name in ("Fields", "Integrals"):
        os.mkdir(os.path.join(folder, name))
    run = subprocess.run([exe, "WG"], cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    text = run.stdout.decode(errors="replace")
    found = re.search(r"\|S21\| = \S+ dB \[ (\S+),", text)
    if run.returncode or not found:
        print(text[-2000:])
        sys.exit("ERMES failed on " + case)
    return float(found.group(1))


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    exe = os.path.abspath(sys.argv[1])
    if not os.path.isfile(exe):
        sys.exit("No such file: " + exe)
    with tempfile.TemporaryDirectory() as tmp:
        lossless, lossy = (abs_S21(exe, case, tmp) for case in ("lossless", "lossy"))
    alpha = -math.log(lossy / lossless) / LENGTH
    error = 100 * (alpha / ALPHA - 1)
    ok = abs(error) < LIMIT
    print("alpha = %.5f Np/m, error %+.3f %% ( limit %.1f %% ): %s" % (alpha, error, LIMIT, "passed" if ok else "FAILED"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
