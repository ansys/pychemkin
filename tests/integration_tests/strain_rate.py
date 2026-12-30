# Copyright (C) 2023 - 2025 ANSYS, Inc. and/or its affiliates.
# SPDX-License-Identifier: MIT
#
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

"""strain rate parameter study for testing the opposed-flow flame reactor."""

from pathlib import Path
import time

import matplotlib.pyplot as plt  # plotting
import numpy as np

import ansys.chemkin.core as ck  # Chemkin
from ansys.chemkin.core import Color

# Chemkin 1-D opposed-flow flame model (steady-state)
from ansys.chemkin.core.diffusionflames.opposedflowflame import OpposedFlame as Flame
from ansys.chemkin.core.inlet import Stream  # external gaseous inlet
from ansys.chemkin.core.logger import logger

# check working directory
current_dir = str(Path.cwd())
logger.debug("working directory: " + current_dir)
# set verbose mode
ck.set_verbose(True)
# set interactive mode for plotting the results
# interactive = True: display plot
# interactive = False: save plot as a PNG file
global interactive
interactive = False

# set numpy printing option
np.set_printoptions(legacy="1.25")

# set mechanism directory (the default Chemkin mechanism data directory)
data_dir = Path(ck.ansys_dir) / "reaction" / "data"
mechanism_dir = data_dir
# including the full file path is recommended
chemfile = str(mechanism_dir / "grimech30_chem.inp")
thermfile = str(mechanism_dir / "grimech30_thermo.dat")
tranfile = str(mechanism_dir / "grimech30_transport.dat")
# create a chemistry set based on GRI 3.0
MyGasMech = ck.Chemistry(chem=chemfile, therm=thermfile, tran=tranfile, label="GRI 3.0")

# preprocess the mechanism files
ierror = MyGasMech.preprocess()
if ierror != 0:
    print("Error: Failed to preprocess the mechanism!")
    print(f"       Error code = {ierror}")
    exit()

# Set up the opposed-flow inlet streams for the diffusion flame simulation
# create the "fuel" stream
fuel = Stream(MyGasMech, label="FUEL")
# set fuel composition: methane diluted with nitrogren
fuel.x = [("CH4", 0.7), ("N2", 0.3)]
# system pressure [dynes/cm2]
fuel.pressure = ck.P_ATM
# fuel temperature [K]
fuel.temperature = 300.0
# fuel inlet velocity [cm/sec]
fuel.velocity = 16.0

# create the oxidizer mixture: air
air = Stream(MyGasMech, label="OXID")
air.x = ck.Air.x()
# oxidizer pressure (same as the fuel stream)
air.pressure = fuel.pressure
# oxidizer temperature (same as the fuel temperature)
air.temperature = fuel.temperature
# oxidizer inlet velocity [cm/sec]
air.velocity = 16.0

# Configure the opposed flame
diffusion_flame = Flame(fuel, label="opposed_flame")
# add the "oxidizer" inlet
diffusion_flame.set_oxidizer_inlet(air)
# define the gap between the two opposing inlets (calculation domain) [cm]
gap = 1.5
diffusion_flame.end_position = gap
# set up of the "flame zone" to establish the guessed species profiles
# flame zone center location [cm]
diffusion_flame.set_reaction_zone_center(0.75)
# flame zone width [cm]
diffusion_flame.set_reaction_zone_width(0.5)
# set the estimated maximum gas temperature [K]
diffusion_flame.set_max_flame_temperature(2200.0)
# set the initial mesh to 26 uniformly distributed grid points
diffusion_flame.set_numb_grid_points(26)
# set the maximum total number of grid points allowed in the calculation (optional)
diffusion_flame.set_max_grid_points(250)
# maximum number of grid points can be added during each grid adaption event (optional)
diffusion_flame.set_max_adaptive_points(5)
# set the maximum values of the grdient and the curvature
# of the solution profiles (optional)
diffusion_flame.set_solution_quality(gradient=0.1, curvature=0.3)

# Set transport property options
# use the mixture averaged formulism to evaluate the mixture transport properties
diffusion_flame.use_mixture_averaged_transport()
# use the multi-component formulism to evaluate the mixture transport properties
# diffusion_flame.use_multicomponent_transport()
# do NOT include the thermal diffusion effect
diffusion_flame.use_thermal_diffusion(mode=False)

# specific the species composition boundary treatment ('comp' or 'flux')
# use 'flux' to keep the net species mass fluxes the same as given by
# the "inlet streams".
diffusion_flame.set_species_boundary_types(mode="flux")
# reset the tolerances in the steady-state solver (optional)
diffusion_flame.steady_state_tolerances = (1.0e-9, 1.0e-5)
diffusion_flame.time_stepping_tolerances = (1.0e-6, 1.0e-4)

# Run the opposed-flow flame simulation

# set up the strain rate parameters
n_cases = 3
inlet_velocity = np.zeros(n_cases, dtype=np.double)
strain_rate = np.zeros(n_cases, dtype=np.double)
mf_profiles = {}
temp_profiles = {}
inlet_velocity = [10.0, 30.0, 60.0]
line_styles = ["r-", "g-", "b-"]
# set the start wall time
start_time = time.time()
# loop over all cases
for n, v in enumerate(inlet_velocity):
    # calculate the representative strain rate
    strain_rate[n] = 2.0 * v / gap
    # reset the inlet velocities
    fuel.velocity = v
    air.velocity = v
    # update the inlet conditions of the flame model
    diffusion_flame.update_fuel_inlet(fuel)
    diffusion_flame.update_oxidizer_inlet(air)

    status = diffusion_flame.run()
    if status != 0:
        print(
            Color.RED
            + "Failed to get a converged solution of the opposed flow flame!"
            + Color.END
        )
        exit()

    # postprocess the solutions
    diffusion_flame.process_solution()

    # get the number of solution grid points
    solutionpoints = diffusion_flame.get_solution_size()
    print(f"Number of solution points = {solutionpoints}.")
    # get the grid profile
    mesh = diffusion_flame.get_solution_variable_profile("distance")
    # get the temperature profile
    tempprofile = diffusion_flame.get_solution_variable_profile("temperature")
    # get the mixture fraction profile
    mfprofile = diffusion_flame.get_solution_variable_profile("mixture_fraction")
    # save the temperature and the mixture fraction profiles for each case
    temp_profiles[f"{strain_rate[n]:.2f}"] = tempprofile
    mf_profiles[f"{strain_rate[n]:.2f}"] = mfprofile
    ###############################################
    # Plot the opposed-flow flame solution profiles
    # =============================================
    # Plot the solution profiles of the opposed-flow flame.
    #
    # .. note ::
    #   You can get profiles of the thermodynamic and the transport properties
    #   by applying ``Mixture`` utility methods to the solution streams.
    #
    plt.plot(mfprofile, tempprofile, line_styles[n])
# compute the total runtime
runtime = time.time() - start_time
print()
print(f"Total simulation duration: {runtime} [sec].")
print()

plt.ylabel("Temperature [K]")
plt.xlabel("Mixture Fraction [-]")
plt.legend([f"Strain Rate {v:.2f} [1/s]" for v in strain_rate])
plt.ylim([800.0, max(tempprofile) * 1.1])

# clean up
ck.done()

# plot results
if interactive:
    plt.show()
else:
    plt.savefig("plot_diffusion_flame_strain_rate.png", bbox_inches="tight")

# return results for comparisons
resultfile = Path(current_dir) / "strainrate.result"
r = resultfile.open(mode="w")
r.write("{\n")

for s in strain_rate:
    results = {}
    results["state-strain_rate"] = s
    tempprofile = temp_profiles[f"{s:.2f}"]
    mfprofile = mf_profiles[f"{s:.2f}"]
    results["state-temperature"] = tempprofile.tolist()
    results["species-mixture_fraction"] = mfprofile.tolist()
    for k, v in results.items():
        r.write(f'"{k}": {v},\n')
r.write("}\n")
r.close()
