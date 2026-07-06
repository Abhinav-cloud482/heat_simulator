# heat_simulator
Interactive 2D heat diffusion simulator in Python using Explicit, Implicit &amp; Crank–Nicolson methods with real-time controls, boundary conditions, irregular geometries, sparse solvers, and live Matplotlib visualization.



# 2D Heat Diffusion Simulator

An interactive **2D Heat Diffusion Simulator** built with **Python**, **NumPy**, **SciPy**, and **Matplotlib**. The project numerically solves the **2D Heat Equation** using multiple finite difference methods while allowing users to adjust physical parameters in real time.

![Python](https://img.shields.io/badge/Python-3.9%2B-blue)
![NumPy](https://img.shields.io/badge/NumPy-Latest-orange)
![SciPy](https://img.shields.io/badge/SciPy-Latest-green)
![Matplotlib](https://img.shields.io/badge/Matplotlib-Latest-red)
![License](https://img.shields.io/badge/License-MIT-yellow)


## Features

- Interactive real-time heat diffusion simulation
- Three numerical solvers:
  - Explicit Finite Difference Method
  - Implicit Method
  - Crank–Nicolson Method
- Adjustable thermal diffusivity (α)
- Adjustable time step (dt)
- Adjustable heat source intensity
- Switch between different boundary conditions:
  - Fixed (Dirichlet)
  - Neumann (Zero Flux)
- Supports irregular domains with:
  - Circular holes
  - Rectangular cutouts
- Built-in numerical stability protection
- Live visualization using Matplotlib animation


## Preview

> Add a GIF or screenshot here after uploading your project.

Example:

```
images/demo.gif
```

or

```markdown
![Simulation](images/demo.gif)
```


## Mathematical Model

The simulator solves the **2D Heat Equation**

\[
\frac{\partial T}{\partial t}
=
\alpha
\left(
\frac{\partial^2 T}{\partial x^2}
+
\frac{\partial^2 T}{\partial y^2}
\right)
+
Q
\]

where

- **T** = Temperature
- **α** = Thermal diffusivity
- **Q** = Heat source


## Numerical Methods

### Explicit Method

- Simple and fast
- Conditionally stable
- Automatically limits the timestep for stability

### Implicit Method

- Unconditionally stable
- Requires solving a sparse linear system
- Suitable for larger timesteps

### Crank–Nicolson Method

- Second-order accurate
- Stable
- Combines explicit and implicit approaches


## Project Structure

```
heat-diffusion/
│
├── heat_diffusion.py
├── README.md
├── requirements.txt
└── images/
    └── demo.gif
```


## Requirements

- Python 3.9+
- NumPy
- SciPy
- Matplotlib

Install dependencies:

```bash
pip install -r requirements.txt
```

or

```bash
pip install numpy scipy matplotlib
```


## Running the Project

Clone the repository

```bash
git clone https://github.com/yourusername/heat-diffusion.git
```

Navigate into the project

```bash
cd heat-diffusion
```

Run

```bash
python heat_diffusion.py
```


## Interactive Controls

### Sliders

| Control | Description |
|----------|-------------|
| Alpha | Thermal diffusivity |
| dt | Simulation timestep |
| Source | Heat source strength |

### Solver Selection

- Explicit
- Implicit
- Crank–Nicolson

### Boundary Conditions

- Fixed (Dirichlet)
- Neumann (Zero Flux)


## Numerical Stability

The explicit solver automatically limits the timestep using

\[
dt_{max}
=
0.2
\frac{dx^2}{\alpha}
\]

to prevent divergence.


## Simulation Components

### Initial Temperature

A Gaussian heat distribution centered in the domain.

### Heat Source

A continuous Gaussian heat source injects energy during simulation.

### Irregular Geometry

The computational domain contains:

- Circular hole
- Rectangular cutout

implemented using a binary mask.


## Libraries Used

- NumPy
- SciPy Sparse Linear Algebra
- Matplotlib
- Matplotlib Widgets
- Matplotlib Animation


## Possible Improvements

- GPU acceleration (CuPy)
- 3D heat diffusion
- Different material properties
- Adaptive mesh refinement
- Temperature probes
- Save simulation as video
- Import custom geometries
- Finite Element Method (FEM)
- OpenGL visualization


## Educational Applications

This project is useful for learning :

- Numerical Methods
- Partial Differential Equations (PDEs)
- Finite Difference Method (FDM)
- Scientific Computing
- Computational Physics
- Heat Transfer
- Sparse Linear Algebra


## Contributing

Contributions are welcome!

Feel free to :

- Open an issue
- Submit a pull request
- Suggest improvements
- Report bugs


## License

This project is licensed under the MIT License.
