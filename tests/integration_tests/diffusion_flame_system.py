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

"""Opposed-flow diffusion flame test."""

from pathlib import Path
import time

import numpy as np

import ansys.chemkin.core as ck  # Chemkin
from ansys.chemkin.core import Color
import ansys.chemkin.core.combustion_mixture_utilities as mixutil

# Chemkin 1-D opposed-flow flame model (steady-state)
from ansys.chemkin.core.diffusionflames.opposedflowflame import OpposedFlame as Flame
from ansys.chemkin.core.inlet import Stream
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

# Create an instance of the Chemistry Set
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
v = 60.0
fuel.velocity = v

# create the oxidizer mixture: air
air = Stream(MyGasMech, label="OXID")
air.x = ck.Air.x()
# oxidizer pressure (same as the fuel stream)
air.pressure = fuel.pressure
# oxidizer temperature (same as the fuel temperature)
air.temperature = fuel.temperature
# oxidizer inlet velocity [cm/sec]
air.velocity = v

# Set up a fuel-oxidizer system
fo_system = mixutil.FuelOxidSystem(
    fuel_mixture=fuel, oxid_mixture=air, added={}, products=["CO2", "H2O", "N2"]
)
# calculate the mixture fraction value of the stoichiometric mixture without
# running the opposed-flow flame simulation.
mixfrac_stoi = fo_system.get_stoichiometric_mixture_fraction()
print(f"Stoichiometric mixture fraction: {mixfrac_stoi}")

# Instantiate the opposed-flow flame model
diffusion_flame = Flame(fuel, label="opposed_flame")

# Configure the opposed flame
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
diffusion_flame.set_species_boundary_types(mode="flux")

# Set solver parameters

# reset the tolerances in the steady-state solver (optional)
diffusion_flame.steady_state_tolerances = (1.0e-9, 1.0e-5)
diffusion_flame.time_stepping_tolerances = (1.0e-6, 1.0e-4)

# Run the opposed-flow flame simulation
#
# set the start wall time
start_time = time.time()
# run the opposed-flow flame simulation
status = diffusion_flame.run()
if status != 0:
    print(
        Color.RED
        + "Failed to get a converged solution of the opposed flow flame!"
        + Color.END
    )
    exit()
# compute the total runtime
runtime = time.time() - start_time
print(f"Total runtime = {runtime:.4f} sec.")

# postprocess the solutions
diffusion_flame.process_solution()

# get the number of solution grid points
solutionpoints = diffusion_flame.get_solution_size()
print(f"Number of solution points = {solutionpoints}.")
# get the grid profile
mesh = diffusion_flame.get_solution_variable_profile("distance")
# get the temperature profile
tempprofile = diffusion_flame.get_solution_variable_profile("temperature")
# get the axial velocity profile
velprofile = diffusion_flame.get_solution_variable_profile("axial_velocity")
# get the mixture fraction profile
mfprofile = diffusion_flame.get_solution_variable_profile("mixture_fraction")
# get NO2 mass fraction profile
h2o2profile = diffusion_flame.get_solution_variable_profile("H2O2")
# find the strain rate and the scalar disspation rate
# at the stoichiometric mixture fraction
i_stoi = np.abs(mfprofile - mixfrac_stoi).argmin()
if i_stoi is not None:
    if i_stoi == 0:
        im = i_stoi
        ip = i_stoi + 1
    elif i_stoi == solutionpoints - 1:
        im = i_stoi - 1
        ip = i_stoi
    else:
        im = i_stoi - 1
        ip = i_stoi + 1
    # calculate the gradients of axial velocity and mixture fraction
    dx = mesh[ip] - mesh[im]
    du = velprofile[ip] - velprofile[im]
    df = mfprofile[ip] - mfprofile[im]
    strain_rate = np.abs(du / dx)
    dfdx = np.abs(df / dx)
    print(f"Strain rate at stoichiometric mixture fraction: {strain_rate:.4f} [1/sec]")
    # compute scalar disspation rate at the stoichiometric mixture fraction
    # flame location
    flame_location = mesh[i_stoi]
    # get the stoichiometric mixture from the solution
    stoi_stream = diffusion_flame.get_solution_stream_at_grid(grid_index=i_stoi)
    # compute the mixture fraction diffusivity of
    # the stoichiometric mixture fraction
    mixfrac_diffusivity = fo_system.get_mixture_frac_diffusivity(
        pres=stoi_stream.pressure,
        temp=stoi_stream.temperature,
        mole_frac=stoi_stream.x,
    )
    # compute the scalar dissipation rate at the stoichiometric mixture fraction
    scalar_dissipation_rate = 2.0 * mixfrac_diffusivity * dfdx * dfdx
    print(
        f"Scalar dissipation rate at stoichiometric mixture fraction: "
        f"{scalar_dissipation_rate:.4f} [1/sec]\n"
    )
else:
    # failed to find the location of the stoichiometric mixture
    strain_rate = 2.0 * v / gap
    print(
        f"Strain rate at stoichiometric mixture fraction not found,"
        f" using default: {strain_rate}\n"
    )

# clean up
ck.done()

# return results for comparisons
resultfile = Path(current_dir) / "opposed_flame_system.result"
results = {}
results["state-stiochimetric_mix_frac"] = mixfrac_stoi
results["state-strain_rate"] = strain_rate
results["state-scalar_dissipation_rate"] = scalar_dissipation_rate
results["state-temperature"] = tempprofile.tolist()
results["state-axial_velocity"] = velprofile.tolist()
results["state-mixture_fraction"] = mfprofile.tolist()
results["species-mole_fractions"] = stoi_stream.x.tolist()
#
r = resultfile.open(mode="w")
r.write("{\n")
for k, v in results.items():
    r.write(f'"{k}": {v},\n')
r.write("}\n")
r.close()
