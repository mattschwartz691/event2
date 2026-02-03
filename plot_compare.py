#!/usr/bin/env python3
"""Compare Fortran, Python, and C++ EVENT2 histogram outputs.
5x3 grid: rows = LO ALL, NLO ALL, NLO CF, NLO CA, NLO TR
columns = (1-T) thrust, heavy jet mass, C-parameter
All plots show x * dsigma/dx * 100.
Fortran/C++ at 1M events, Python at 100K events."""

import numpy as np
import matplotlib.pyplot as plt
import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))

def load_histogram(filename):
    """Load histogram data, skipping comment header."""
    data = np.loadtxt(filename, comments='#')
    return data[:, 0], data[:, 1]

def load_trio(hist_id):
    """Load Fortran, C++, and Python histograms for a given ID."""
    results = {}
    for prefix, label in [('f', 'Fortran'), ('cpp_old', 'C++ (original)'), ('cpp', 'C++ (modern)'), ('py', 'Python')]:
        fn = f'data/{prefix}_histogram_{hist_id}.dat'
        if os.path.exists(fn):
            results[label] = load_histogram(fn)
    return results

def make_step_xy(x_centers, y_vals):
    """Convert bin centers + values to step-plot coordinates.
    Returns x_edges and y_step arrays for plt.plot with step style."""
    if len(x_centers) < 2:
        return x_centers, y_vals
    dx = x_centers[1] - x_centers[0]
    # Build bin edges
    edges = np.empty(len(x_centers) + 1)
    edges[0] = x_centers[0] - dx/2
    edges[1:] = x_centers + dx/2
    return edges, y_vals

# Histogram ID mapping
hist_ids = [
    [11, 30, 31],      # A (LO) ALL  — NA=1, ORD=10
    [1, 20, 21],       # B (NLO) ALL — NA=2, ORD=0
    [2, 40, 43],       # B (NLO) CF
    [3, 41, 44],       # B (NLO) CA
    [4, 42, 45],       # B (NLO) TR
]

row_labels = [
    r'A (LO)',
    r'B (NLO) ALL',
    r'B (NLO) $C_F$',
    r'B (NLO) $C_A$',
    r'B (NLO) $T_R n_f$',
]

col_labels = [r'$(1-T)$', r'$\rho_H$ (HJM)', r'$C$']
col_vars = [r'(1-T)', r'\rho', r'C']

colors = {'Fortran': 'k', 'C++ (original)': 'r', 'C++ (modern)': 'g', 'Python': 'b'}
styles = {'Fortran': '-', 'C++ (original)': '--', 'C++ (modern)': '-.', 'Python': ':'}
linewidths = {'Fortran': 1.5, 'C++ (original)': 1.5, 'C++ (modern)': 1.5, 'Python': 1.5}

fig, axes = plt.subplots(5, 3, figsize=(15, 20))

for row in range(5):
    for col in range(3):
        ax = axes[row, col]
        hid = hist_ids[row][col]
        trio = load_trio(hid)

        for label, (x_raw, y_raw) in trio.items():
            if col == 0:
                # Thrust: x_raw is T (0.5 to 1.0), hist already has (1-T) factor
                # Convert to plot vs tau = 1-T
                x = 1 - x_raw[::-1]
                y = y_raw[::-1]
            else:
                # HJM and C-param: hist already contains x*dsigma/dx
                x = x_raw
                y = y_raw

            edges, yvals = make_step_xy(x, y)
            ax.stairs(yvals, edges, color=colors[label], linestyle=styles[label],
                      linewidth=linewidths[label], label=label)

        ax.legend(fontsize=7)
        ax.grid(True, alpha=0.3)

        # x limits and auto y-limits from visible data
        if col == 0:
            xlo, xhi = 0.01, 0.45
            ax.set_xlabel(r'$\tau = 1-T$')
        elif col == 1:
            xlo, xhi = 0.03, 0.35
            ax.set_xlabel(r'$\rho_H$')
        else:
            xlo, xhi = 0.03, 0.9
            ax.set_xlabel(r'$C$')

        ax.set_xlim(xlo, xhi)

        # Set y-limits based on visible data range
        all_y_visible = []
        for label, (x_raw, y_raw) in trio.items():
            if col == 0:
                x_plot = 1 - x_raw[::-1]
                y_plot = y_raw[::-1]
            else:
                x_plot = x_raw
                y_plot = y_raw
            mask = (x_plot >= xlo) & (x_plot <= xhi)
            if np.any(mask):
                all_y_visible.extend(y_plot[mask])

        if all_y_visible:
            ymin = min(all_y_visible)
            ymax = max(all_y_visible)
            margin = 0.1 * (ymax - ymin) if ymax != ymin else 1.0
            ax.set_ylim(ymin - margin, ymax + margin)

        v = col_vars[col]
        ax.set_ylabel(rf'${v} \, d\sigma/d{v} \times 100$', fontsize=9)
        ax.set_title(f'{col_labels[col]}  :  {row_labels[row]}', fontsize=10)

plt.tight_layout()
os.makedirs('figures', exist_ok=True)
plt.savefig('figures/event2_comparison.pdf', dpi=150, bbox_inches='tight')
plt.savefig('figures/event2_comparison.png', dpi=150, bbox_inches='tight')
print("Saved figures/event2_comparison.pdf and .png")
