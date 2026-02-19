# Project Plan: Real-Time 3D Atomic Molecular Dynamics Simulator

## Overview
A real-time, interactive 3D molecular dynamics (MD) simulation engine written in C++. It simulates atomic interactions using the Lennard-Jones potential and integrates equations of motion via the Velocity Verlet algorithm. The project emphasizes interactive visualization and real-time parameter tuning.

## Architecture

### Tech Stack
- **Language:** C++17 (or C++20)
- **Build System:** CMake
- **Graphics API:** OpenGL 3.3+ Core Profile
- **Windowing & Input:** GLFW
- **GUI:** Dear ImGui
- **Math Library:** GLM
- **Asset Loading (Optional):** stb_image (if textures are needed later)

### Core Components
1.  **Application Core (`App`)**
    - Manages the main loop, window creation, and event handling.
    - Integrates the simulation and rendering subsystems.

2.  **Physics Engine (`PhysicsSystem`)**
    - **Data Structure:** Structure-of-Arrays (SoA) or Array-of-Structures (AoS) for particle data (position, velocity, force, mass).
    - **Potential:** Lennard-Jones (12-6 potential) for modeling Van der Waals forces.
    - **Integrator:** Velocity Verlet (symplectic, energy-conserving).
    - **Boundary Conditions:** Periodic Boundary Conditions (PBC) or reflective walls.
    - **Optimization:** Cell Lists (O(N)) or Verlet Lists for neighbor searching (initially O(N^2) for simplicity).

3.  **Renderer (`RenderSystem`)**
    - **Instanced Rendering:** Efficiently draws thousands of spheres (atoms) using a single draw call with instance buffers for position/color.
    - **Shaders:** Blinn-Phong lighting or PBR for realistic atom appearance.
    - **Camera:** Arcball or Fly camera for navigating the 3D space.

4.  **UI Overlay (`GuiLayer`)**
    - **Controls:** Sliders for simulation parameters (timestep `dt`, temperature `T`, LJ parameters `epsilon`, `sigma`).
    - **Visualization:** Real-time plots for Total Energy, Kinetic Energy, Potential Energy, and Temperature.

## Milestones

### Phase 1: Foundation & Setup
- [ ] **M1.1**: Set up CMake project structure.
- [ ] **M1.2**: Integrate dependencies (GLFW, GLM, glad/glew, ImGui).
- [ ] **M1.3**: Create a basic window with an OpenGL context and an ImGui loop.

### Phase 2: Rendering Basics
- [ ] **M2.1**: Implement a basic Camera class (view/projection matrices).
- [ ] **M2.2**: Set up a Shader class and load basic vertex/fragment shaders.
- [ ] **M2.3**: Implement Sphere rendering (mesh generation or loading).
- [ ] **M2.4**: Implement Instanced Rendering to draw multiple spheres efficiently.

### Phase 3: Physics Implementation
- [ ] **M3.1**: Define Particle structure and initialize a simple grid of atoms.
- [ ] **M3.2**: Implement the Velocity Verlet integrator.
- [ ] **M3.3**: Implement Lennard-Jones force calculation (naive O(N^2)).
- [ ] **M3.4**: Add simple boundary conditions (reflective box).

### Phase 4: Interactive Simulation
- [ ] **M4.1**: Connect simulation step to the main loop (fixed timestep updates).
- [ ] **M4.2**: Add ImGui controls for gravity (optional), timestep, and damping.
- [ ] **M4.3**: Implement Periodic Boundary Conditions (PBC).
- [ ] **M4.4**: Add a thermostat (e.g., velocity rescaling) to control temperature.

### Phase 5: Optimization & Polish
- [ ] **M5.1**: Optimize force calculation using Cell Lists or Neighbor Lists (O(N)).
- [ ] **M5.2**: Add visual polish (color coding by velocity/energy, better lighting).
- [ ] **M5.3**: Implement real-time plotting of energy conservation (ImPlot or custom).
- [ ] **M5.4**: Save/Load simulation state support.

## Questions for Director
1.  Should the simulation support multi-threading (OpenMP) from the start, or focus on single-threaded correctness first?
2.  Are there specific performance targets (e.g., number of particles) we should aim for (1k, 10k, 100k)?
3.  Should we support arbitrary 3D models for atoms, or are procedural spheres sufficient?
