# EVENT2 Ports

Ports of the EVENT2 NLO QCD e+e- annihilation event generator to C++ and Python.

**Reference:** S. Catani & M.H. Seymour, Phys. Lett. B378 (1996) 287.

EVENT2 computes jet observables (thrust, heavy jet mass, C-parameter) at next-to-leading order using the Catani-Seymour dipole subtraction method.

## Files

| File | Description |
|---|---|
| `thrust.f` | Fortran implementation |
| `histlib.f` | Histogram library for Fortran (file output) |
| `thrust_orig.cpp` | Direct C++ port (global state, mirrors Fortran structure) |
| `thrust_modern.cpp` | Modern C++ rewrite (encapsulated state, std::optional, RAII) |
| `thrust.py` | Python port (requires numpy) |
| `plot_compare.py` | 4-way comparison plotter (requires numpy, matplotlib) |

## Building and Running

### Fortran
```bash
gfortran -O2 -o event2_f thrust.f histlib.f
./event2_f
```
Edit `NEV` on line 9 of `thrust.f` to change the number of events (default: 1000000).

### C++ (original)
```bash
g++ -O2 -std=c++17 -o event2_cpp_orig thrust_orig.cpp
./event2_cpp_orig [nev]
```

### C++ (modern)
```bash
g++ -O2 -std=c++17 -o event2_cpp thrust_modern.cpp
./event2_cpp [nev]
```
Both accept optional command-line argument for number of events (default: 1000000).

### Python
```bash
python3 thrust.py
```
Edit `nev` on line 1536 to change the number of events (default: 100000).

### Plotting
```bash
python3 plot_compare.py
```
Reads histogram files from `data/` and writes comparison plots to `figures/`.

## Output

Each implementation writes histogram files to `data/`:
- Fortran: `data/f_histogram_XX.dat`
- C++ (original): `data/cpp_old_histogram_XX.dat`
- C++ (modern): `data/cpp_histogram_XX.dat`
- Python: `data/py_histogram_XX.dat`

The comparison plot (`figures/event2_comparison.pdf`) shows a 5x3 grid:
- **Rows:** LO ALL, NLO ALL, NLO C_F, NLO C_A, NLO T_R n_f
- **Columns:** Thrust (1-T), Heavy Jet Mass (rho_H), C-parameter

All distributions are plotted as x * dsigma/dx * 100, with the factor of x providing IR suppression for the NLO cancellations.

## Observables

- **Thrust:** T = max_n (sum_i |p_i . n|) / (sum_i |p_i|). Histogrammed vs T with weight (1-T).
- **Heavy Jet Mass:** rho = max(M_1^2, M_2^2) / s, where hemispheres are defined by the thrust axis. For N=3 massless partons, rho = 1-T exactly.
- **C-parameter:** C = 3(1 - Tr(Theta^2))/2, where Theta_ij = (1/sum|p|) sum_k p_k^i p_k^j / |p_k|.

## Performance (1M events)

| Implementation | Time | Events/sec |
|---|---|---|
| Fortran (`gfortran -O2`) | 5.9s | 170K/s |
| C++ original (`g++ -O2`) | 4.3s | 233K/s |
| C++ modern (`g++ -O2`) | 4.3s | 231K/s |
| Python (numpy) | ~41 min (100K) | 406/s |

## Design Notes (C++)

The C++ port uses modern idioms:
- All state encapsulated in an `Event2` class (no globals)
- Functions return structs with color decomposition instead of setting globals as side effects
- `std::optional` for skip-event flow control instead of global booleans
- `std::vector` for histogram bins (RAII, no manual memory management)
- Built-in timing via `std::chrono`
