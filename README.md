# ratatui-spectral-dashboard

**Your microservice graph, rendered in your terminal. No Grafana. No browser. Just `cargo run`.**

[![CI](https://github.com/SuperInstance/ratatui-spectral-dashboard/actions/workflows/ci.yml/badge.svg)](https://github.com/SuperInstance/ratatui-spectral-dashboard/actions)

```text
┌─────────────────────────────────────────────────────────────────────────┐
│                      Spectral Graph Dashboard                          │
├─────────────────────────────────────────────────────────────────────────┤
│ [a] Adjacency  [c] Communities  [f] Fiedler  [r] Resistance  [q] Quit  │
├──────────────────────────────┬──────────────────────────────────────────┤
│  ┌─ Adjacency Matrix ─────┐  │  ┌─ Fiedler Vector ─────────────────┐  │
│  │  █·█···                 │  │  │       ██                        │  │
│  │  ·█·█··                 │  │  │     ████                        │  │
│  │  █·█·██                 │  │  │   ██████                        │  │
│  │  ·██·█·                 │  │  │ ████████                        │  │
│  │  ··██·█                 │  │  │██████████                       │  │
│  │  ···██·   n=6           │  │  │    λ₂=0.382   ▁▂▃▄▅▆▇█        │  │
│  └─────────────────────────┘  │  └──────────────────────────────────┘  │
│                               │  ┌─ Cheeger ─────────────────────────┐  │
│                               │  │ ▓▓▓▓▓▓▓▓░░ h(G)=0.684            │  │
│                               │  └─────────────────────────────────────┘  │
└─────────────────────────────────────────────────────────────────────────┘
```

## What

`ratatui-spectral-dashboard` is a standalone Rust crate that builds a live terminal dashboard from spectral graph data. It uses `cathedral-probe` style algorithms (Fiedler vector, Cheeger constant, community detection, effective resistance) and renders them through `ratatui`.

The result is a completely self-contained terminal app that:

- Computes the **adjacency matrix** of your graph
- Finds the **Fiedler vector** (second smallest Laplacian eigenvector)
- Estimates the **Cheeger constant** (graph bottleneck measure)
- Detects **communities** via spectral bisection
- Computes **effective resistance** between all node pairs
- Ranks **node importance** by total resistance
- Displays everything as a live terminal dashboard

## Quick Start

```bash
# Clone and run
git clone https://github.com/SuperInstance/ratatui-spectral-dashboard
cd ratatui-spectral-dashboard
cargo run
```

Or create your own app:

```toml
[dependencies]
ratatui-spectral-dashboard = { git = "https://github.com/SuperInstance/ratatui-spectral-dashboard" }
```

Then:

```rust
use ratatui_spectral_dashboard::{
    spectral::{barbell, SpectralProbe},
    dashboard::{DisplayMode, SpectralDashboard},
};

let adj = barbell(5, 3); // two 5-cliques with a 3-length path
let probe = SpectralProbe::from_adjacency(adj);
let dash = SpectralDashboard::new(&probe);
```

## Controls

| Key | View |
|-----|------|
| `a` | Adjacency matrix heat map + Fiedler bar chart |
| `c` | Community detection results |
| `f` | Fiedler vector detail + Cheeger gauge |
| `r` | Effective resistance rankings + heat map |
| `q` / `Esc` | Quit |

## Architecture

```
┌──────────────────────────────────────────────────────────┐
│                     SpectralProbe                        │
│  ┌──────────┐  ┌──────────────┐  ┌────────────────────┐ │
│  │ Fiedler  │  │ Communities  │  │ Effective          │ │
│  │ Vector   │  │ (Spectral    │  │ Resistance         │ │
│  │ (λ₂)     │  │  Bisection)  │  │ (Pseudo-inverse)   │ │
│  ├──────────┤  ├──────────────┤  ├────────────────────┤ │
│  │ Cheeger  │  │ Spectral Gap │  │ Node Ranking       │ │
│  │ Constant │  │              │  │ (Total R sum)      │ │
│  └──────────┘  └──────────────┘  └────────────────────┘ │
└──────────────────────────────────────────────────────────┘
                        │
                        ▼
┌──────────────────────────────────────────────────────────┐
│                   SpectralDashboard                      │
│  ┌──────────┐  ┌──────────────┐  ┌────────────────────┐ │
│  │ HeatMap  │  │ BarChart     │  │ Gauge / List       │ │
│  │ Widget   │  │ Widget       │  │ Widgets            │ │
│  └──────────┘  └──────────────┘  └────────────────────┘ │
└──────────────────────────────────────────────────────────┘
```

## Algorithms

### Fiedler Vector

The Fiedler vector is the eigenvector corresponding to the second-smallest eigenvalue (λ₂) of the graph Laplacian. For an undirected graph G = (V, E) with adjacency A and degree matrix D, the Laplacian L = D − A.

We use the **folded spectrum method**: power iteration on (λ_max I − L), deflating both the constant eigenvector (λ₁ = 0) and the λ_max eigenvector. This reliably finds λ₂ and its eigenvector.

### Cheeger Constant

Given the Fiedler vector, we sort vertices by their Fiedler component and find the sweep cut that minimizes:

```
h(S) = |∂(S)| / min(vol(S), vol(V\S))
```

This approximates the sparsest cut of the graph.

### Community Detection

Recursive spectral bisection: find the Fiedler vector, split vertices by sign of the Fiedler component, recurse on each partition until the Cheeger-constant improvement falls below a threshold.

### Effective Resistance

The pseudo-inverse L⁺ of the Laplacian is computed via full eigendecomposition of L. Effective resistance between nodes i and j is:

```
R_ij = L⁺_ii + L⁺_jj − 2·L⁺_ij
```

Nodes with low total effective resistance are more central (network "hubs").

## Graph Generators

Built-in generators for testing:

| Function | Description |
|----------|-------------|
| `cycle(n)` | n-cycle graph (vertices on a circle) |
| `path(n)` | n-vertex path graph (line) |
| `barbell(m, k)` | Two m-cliques connected by a k-path |
| `erdos_renyi(n, p)` | Random graph with edge probability p |

## Dashboard Views

### Adjacency View

Shows the adjacency matrix as a block-character heat map (█ = edge, ▒ = weight, · = no edge) alongside a horizontal bar chart of the Fiedler vector and a Cheeger constant gauge.

### Communities View

Lists every detected community with color-coded cluster labels, member vertices, spectral gap, Cheeger constant, and graph size.

### Fiedler View

Full detail: Fiedler value λ₂, min/max of the eigenvector, per-vertex horizontal bar chart (green = positive, red = negative), and the Cheeger gauge.

### Resistance View

Ranked node importance by total effective resistance (lower = more central) with bar visualization, plus a heat map of the full resistance matrix.

## Tests

```bash
cargo test      # 49+ unit tests for spectral analysis + dashboard rendering
cargo clippy    # zero warnings
```

Tests cover:
- Laplacian construction (row sums zero, symmetry)
- Fiedler vector orthogonality to constant vector
- Eigenvalue accuracy on path/cycle/barbell graphs
- Effective resistance symmetry and positivity
- Resistance ranking monotonicity
- Dashboard widget rendering in all 4 modes
- Edge cases (tiny terminals, large matrices, disconnected graphs)

## About

Built with:
- [ratatui](https://ratatui.rs/) — Rust TUI framework
- [ndarray](https://crates.io/crates/ndarray) — N-dimensional arrays
- [crossterm](https://crates.io/crates/crossterm) — Terminal manipulation

Inspired by [cathedral-probe](https://crates.io/crates/cathedral-probe) — spectral graph analysis for Rust.

## License

MIT
