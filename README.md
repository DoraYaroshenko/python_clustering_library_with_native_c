# SymNMF Clustering in C with a Python Interface

Symmetric Non-negative Matrix Factorization (SymNMF) clustering, implemented in
ANSI C and exposed to Python as a native extension module (Python C API).
`analysis.py` compares SymNMF with k-means using the silhouette score.

Software Project course, Tel Aviv University (grade: 100). With Geut Hadadi.

## Requirements

- Linux with GCC and make
- Python 3.10 or newer, including its development headers (`python3-dev` on Ubuntu)
- Python packages:

```bash
pip install numpy pandas scikit-learn setuptools
```

## Build

```bash
make            # C program (./symnmf) and Python extension
make symnmf     # C program only
make clean      # remove build output
```

## Use

```bash
./symnmf <goal> <input.txt>                # goal: sym | ddg | norm
python3 symnmf.py <k> <goal> <input.txt>   # goal: sym | ddg | norm | symnmf
python3 analysis.py <k> <input.txt>        # silhouette scores: SymNMF and k-means
```

| Goal | Output |
|---|---|
| `sym` | similarity matrix |
| `ddg` | diagonal degree matrix |
| `norm` | normalized similarity matrix |
| `symnmf` | final factor matrix H (Python only) |

`k` is the number of clusters, with 1 < k < number of points.

The input file has one point per line, with comma-separated coordinates and a
newline after the last point. For the Python programs, write coordinates with a
decimal point (`1.0`, not `1`): the extension accepts only floating-point values.

Example:

```bash
printf '1.0,0.0\n1.1,0.1\n5.0,5.0\n5.1,4.9\n' > points.txt
./symnmf sym points.txt
python3 symnmf.py 2 symnmf points.txt
python3 analysis.py 2 points.txt
```

## Memory check

Check the C program for memory leaks with Valgrind:

```bash
valgrind --leak-check=full ./symnmf norm points.txt
```

## Files

| File | Contents |
|---|---|
| `symnmf.c`, `symnmf.h` | core algorithm and the C command-line program |
| `symnmfmodule.c` | Python C API bindings |
| `setup.py` | builds the `_symnmf` extension |
| `symnmf.py` | Python command-line program |
| `analysis.py` | comparison with k-means |
| `input_data.txt` | small sample input for the C program |
