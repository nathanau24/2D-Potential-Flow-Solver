NACA 4-Digit Airfoil Potential Flow Solver

Overview
This project is a 2D potential flow solver developed in MATLAB to simulate and analyse the aerodynamic performance of NACA 4-digit airfoils. The solver utilises the **Constant-Strength Doublet Panel Method** to model the flow field around the geometry and calculate key aerodynamic coefficients.

Key Features
- Automated Airfoil Generation: Generates coordinates for any NACA 4-digit profile using a cosine distribution to ensure higher panel density at the leading and trailing edges.
- Potential Flow Solver: Implements a numerical solution based on doublet panels, including the application of the **Kutta Condition** to ensure physically accurate flow at the trailing edge.
- Aerodynamic Analysis: Computes the lift coefficient ($C_L$) for specified angles of attack and freestream velocities.
- Flow Visualisation: 
  - Streamlines: Generates streamlines to visualise the flow path around the airfoil.
  - Velocity Vectors: Produces quiver plots to illustrate local flow velocity and direction.
- Validation: Includes a comparison routine for the NACA 2412 airfoil to validate the solver’s results against **XFOIL** data across various panel densities ($N = 100, 200, 500$).

File Structure
matlab_coursework_mainscript.m: The primary script that manages user inputs, executes the solver, performs the XFOIL validation, and generates all visualisations.
panelgen.m: A geometry function that calculates the camber line and thickness distribution to produce the airfoil coordinates.
cdoublet.m: A numerical utility that computes the horizontal and vertical velocity components produced by a constant-strength doublet panel.

## Usage
1.  Ensure all `.m` files and the XFOIL validation data (`XFOIL_2412.txt`) are in your MATLAB path.
2.  Run `matlab_coursework_mainscript.m`.
3.  Follow the command window prompts to enter:
    * NACA 4-digit code (e.g., `2412`).
    * Freestream velocity ($m/s$).
    * Angle of attack (degrees).
    * Number of panels (must be an even integer).
4.  The script will display the calculated lift coefficient and save several visualisation plots (Streamlines and Velocity Vectors) programmatically.
