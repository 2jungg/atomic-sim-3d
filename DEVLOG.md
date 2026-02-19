# DEVLOG

## 2026-02-19
- Initialized CMake project with `FetchContent` to build raylib from source.
- Implemented atomic MD core:
  - Lennard-Jones potential with cutoff and energy shift (V(rc)=0)
  - Velocity Verlet integrator
  - Periodic boundary conditions (PBC) + minimum image convention
  - Cell-linked list neighbor search (O(N))
  - Simple temperature relaxation thermostat (velocity rescale)
- Added real-time 3D visualization:
  - Free camera controls
  - Atom rendering as batched 3D points
  - Box wireframe + HUD overlay
  - Presets 1k/5k/20k switchable via 1/2/3
