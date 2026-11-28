# Convergence Test (1D)

This example case contains an automated convergence test using a 1D, two-component advection case.
To run the case, enable execution permissions with `chmod +x ./submitJobs.sh`, set the `ROOT_DIR`
and `MFC_DIR` variables and execute the bash script `./submitJobs.sh` in a terminal. By default, the
script runs the case for 6 different grid resolutions with 1st, 3rd, and 5th order spatial reconstructions.
Edit the variables at the top of the script to modify these settings. You can also set the `ME`
variable to run different model equations and the `RS` variable to run different Riemann solvers.

After the simulations finish, run `python3 plot.py` in a terminal to generate convergence plots with
matplotlib. This command plots the L1, L2, and Linf error norms and saves the results to
`errors.csv`.
