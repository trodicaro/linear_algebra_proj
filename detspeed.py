"""Part 1 is Jim Hefferon's program from Linear Algebra, 4th ed., Topic "Speed of
Calculating Determinants", pp. 373-374, in Python 3 syntax, with its imports moved
to the top and its interactive demo left out (GNU FDL or CC BY-SA 2.5).
Part 2 runs Laplace expansion, Gaussian elimination, Chio's condensation and the
Bareiss algorithm on the same random integer matrices and prints Tables 1 and 2
of the paper, tab-separated.
"""

import random
import timeit

# Part 1: Hefferon's program

def random_matrix(num_rows, num_cols):
    m = []
    for col in range(num_cols):
        new_row = []
        for row in range(num_rows):
            new_row.append(random.uniform(0,100))
        m.append(new_row)
    return m

def gauss_method(m):
    num_rows, num_cols = len(m), len(m[0])
    for p_row in range(num_rows):
        for row in range(p_row+1, num_rows):
            factor = -m[row][p_row] / float(m[p_row][p_row])
            new_row = []
            for col_num in range(num_cols):
                p_entry, entry = m[p_row][col_num], m[row][col_num]
                new_row.append(entry+factor*p_entry)
            m[row] = new_row
    return m

def do_matrix(num_rows):
    gauss_method(random_matrix(num_rows, num_rows))

for num_rows in [10,20,30,40,50,60,70,80,90,100]:
    s = "do_matrix("+str(num_rows)+")"
    t = timeit.timeit(stmt=s, setup="from __main__ import do_matrix",
                      number=100)
    print("num_rows=", num_rows, " seconds=", t)

# Part 2: four methods side by side

def integer_matrix(n):
    return [[random.randint(1, 99) for _ in range(n)] for _ in range(n)]


def laplace(a):
    if len(a) == 1:
        return a[0][0]
    total = 0
    sign = 1
    for j in range(len(a)):
        minor = [[row[k] for k in range(len(row)) if k != j] for row in a[1:]]
        total += sign * a[0][j] * laplace(minor)
        sign = -sign
    return total


def chio(a, sizes=None):
    divisor = 1
    while len(a) > 1:
        corner = a[0][0]
        top_row = a[0]
        divisor *= corner ** (len(a) - 2)
        smaller = []
        for row in a[1:]:
            new_row = []
            for entry, top in zip(row[1:], top_row[1:]):
                new_row.append(corner * entry - row[0] * top)
            smaller.append(new_row)
        a = smaller
        if sizes is not None:
            largest = max(abs(x) for row in a for x in row)
            sizes.append(len(str(largest)))
    return a[0][0] // divisor


def bareiss(a, sizes=None):
    n, previous = len(a), 1
    for k in range(n - 1):
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[k][k] * a[i][j] - a[i][k] * a[k][j]) // previous
        previous = a[k][k]
        if sizes is not None:
            sizes.append(len(str(max(abs(a[i][j]) for i in range(k + 1, n) for j in range(k + 1, n)))))
    return a[n - 1][n - 1]


def microseconds(method, a):
    timer = timeit.Timer(lambda: method([row[:] for row in a]))
    runs, _ = timer.autorange()
    return min(timer.repeat(3, runs)) / runs * 1e6


METHODS = {"Laplace": laplace, "Gauss (Hefferon)": gauss_method, "Chio": chio, "Bareiss": bareiss}
print("PART 2: four methods side by side (about a minute; Laplace is slow at 9 rows)...")

print("TABLE 1  Microseconds per determinant, same random integer matrix for all four")
print("\t".join(["Rows n"] + list(METHODS)))
times = {}
for n in list(range(2, 10)) + [10, 12, 14, 16]:
    a = integer_matrix(n)
    methods = METHODS if n <= 9 else {k: f for k, f in METHODS.items() if k != "Laplace"}
    times[n] = {name: microseconds(f, a) for name, f in methods.items()}
    print("\t".join([str(n)] + [f"{times[n][name]:,.1f}" if name in times[n] else "-" for name in METHODS]))

print("TABLE 2  Digits in the largest number produced (integer matrices)")
print("\t".join(["Rows n", "Chio", "Bareiss", "The determinant itself"]))
for n in range(2, 13):
    a = integer_matrix(n)
    chio_sizes, bareiss_sizes = [], []
    det = chio(a, chio_sizes)
    bareiss(a, bareiss_sizes)
    print("\t".join(map(str, [n, max(chio_sizes), max(bareiss_sizes), len(str(abs(det)))])))

print("NUMBERS FOR THE TEXT")
print("Going from 8 to 9 rows multiplied the time by (factorial growth predicts about 9, cubic about 1.4):")
for name in METHODS:
    print(f"  {name}: {times[9][name] / times[8][name]:.1f}")
print("At 16 rows, compared with Gauss's Method:")
for name in ["Chio", "Bareiss"]:
    print(f"  {name} took {times[16][name] / times[16]['Gauss (Hefferon)']:.1f} times as long")
