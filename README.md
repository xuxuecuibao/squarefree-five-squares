# Five squarefree squares: verification

This directory contains the three standalone verification programs and their expected transcripts. It uses a GNU-compatible 64-bit C++17 compiler, at least 2 GiB available RAM, and Python 3.8 or later with the standard library. The reference run used GCC 14.2.0 and Python 3.12.16.

From this directory run

~~~sh
sha256sum -c SHA256SUMS
g++ -std=c++17 -O3 -fopenmp cert_large.cpp -o cert_large
OMP_NUM_THREADS=3 ./cert_large > four.actual
python3 cert_finite_checks.py > finite.actual
python3 check_analytic.py > analytic.actual
diff -u four_squares.txt four.actual
diff -u finite_checks.txt finite.actual
diff -u analytic_checks.txt analytic.actual
~~~

For a serial run omit the OpenMP flag. Do not pass optimization flags to Python. Successful comparisons are silent.

- **cert_large.cpp** builds exact progressions of four-square sums, using packed bitsets and a segmented odd squarefree sieve.
- **cert_finite_checks.py** verifies the small exceptions, the interval estimates for the fifth root, and the endpoint inequalities up to ten to the twenty-sixth power.
- **check_analytic.py** verifies the two local fibers, the prime sum, and the sign of the analytic bound at its endpoint with exact arithmetic.

Each program checks the expected results internally. The transcript comparisons provide an additional reproducibility check.
