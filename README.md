# atomic-sim-3d

A minimal real-time **3D atomic (Lennard–Jones) molecular dynamics** simulator written in C++.

- Physics: Lennard–Jones potential + Velocity Verlet integrator
- Boundary: Periodic Boundary Conditions (PBC)
- Visualization: real-time 3D view (raylib)
- Presets: **1k / 5k / 20k atoms** switchable at runtime (1/2/3)

## Build

```bash
cd /home/ubuntu/projects/atomic-sim-3d
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/atomic-sim-3d
```

> First build will take a bit because it fetches and builds raylib.

## Controls

- `1` / `2` / `3`: atom count preset (1k / 5k / 20k) **(reinitializes)**
- `SPACE`: pause
- `R`: reset (reinitialize)
- `[` / `]`: target temperature down/up **(reinitializes)**
- `-` / `=`: box size (density) up/down **(reinitializes)**
- Mouse + WASD: free camera
- `H`: toggle help overlay

## Notes

- This is an **atomic** MD simulation (single-site LJ particles). With temperature + density controls you can observe gas/liquid/solid-like behavior.
- Simulating *real water molecules* (rigid bonds/angles + electrostatics + long-range solvers like PME) is a larger follow-up step.
