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

r""".. _ref_diffusion_flame_system:

======================================================
Mixture properties of an opposed-flow diffusion flame
======================================================

The *opposed-flow flame* model is frequently used as a numerical tool
to study the flame structures under fluid dynamic stress without the interferences
from the wall. This setup reveals how the flame structure would response to
the strain rate imposed by the mean flow field (or to some extent by the turbulence).

A global characteristic strain rate can be derived from the velocities and
the distance between the two opposing inlets. However, by introducing the
`FuelOxidSystem` module, it becomes straightforward to to analyze the non-premixed
flame by referring to the `mixture fraction` of the fuel-oxidizer streams of
the opposed-flow configuration. A better characteristic strain rate or scalar
dissipation rate can be obtained with respect to the mixture fraction at
the stoichiometric point.
"""

# sphinx_gallery_thumbnail_path = '_static/plot_diffusion_flame_system.png'

################################################
# Import PyChemkin packages and start the logger
# ==============================================

from pathlib import Path
import time

import matplotlib.pyplot as plt  # plotting
import numpy as np

import ansys.chemkin.core as ck  # Chemkin
from ansys.chemkin.core import Color
import ansys.chemkin.core.combustion_mixture_utilities as mixutil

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
interactive = True

##########################################
# Create an instance of the Chemistry Set
# ========================================
# The mechanism loaded is the GRI 3.0 mechanism for methane combustion.
# The mechanism and its associated data files come with the standard Ansys Chemkin
# installation under the subdirectory *"/reaction/data"*.
#
# .. note::
#   The transport data *must* be included and preprocessed because
#   the transport processes, *convection and diffusion*, are important to
#   sustain the flame structure.
#

# set mechanism directory (the default Chemkin mechanism data directory)
data_dir = Path(ck.ansys_dir) / "reaction" / "data"
mechanism_dir = data_dir
# including the full file path is recommended
chemfile = str(mechanism_dir / "grimech30_chem.inp")
thermfile = str(mechanism_dir / "grimech30_thermo.dat")
tranfile = str(mechanism_dir / "grimech30_transport.dat")
# create a chemistry set based on GRI 3.0
MyGasMech = ck.Chemistry(chem=chemfile, therm=thermfile, tran=tranfile, label="GRI 3.0")

##############################
# Preprocess the Chemistry Set
# ============================

# preprocess the mechanism files
ierror = MyGasMech.preprocess()
if ierror != 0:
    print("Error: Failed to preprocess the mechanism!")
    print(f"       Error code = {ierror}")
    exit()

##########################################################################
# Set up the opposed-flow inlet streams for the diffusion flame simulation
# ========================================================================
# The opposed-flow flame has two opposing inlet streams separated by a small gap.
# Conventionally the "fuel" inlet is located at x = 0, and the "oxidizer" inlet
# is at the opposite end of the separation (in reality the nozzles are
# arranged vertically).
# A strained non-premixed flame (or diffusion flame) can be established in
# the gap between the inlets by tuning the velocities and the mixture properties
# of the two inlet streams.
#
# This stream is a mixture with the addition of the
# *inlet flow rate*. You can specify the inlet gas properties the same way you
# set up a mixture. Here the recipe is used to set up the species
# mole fractions of the fuel mixture. For convenience, the pre-defined ``Air()``
# in PyChemkin is used to set the composition of the ``air`` mixture.
# The inlet velocity is assigned by the ``velocity`` method.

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

###############################
# Set up a fuel-oxidizer system
# =============================
# Instantiate the fuel-oxidizer system to calculate the mixture fraction
# value of the stoichiometric mixture. For the opposed-flow flame, it is
# nature to use the fuel and the oxidizer inlet streams to define the system.
# The mixture fraction value of the `FuelOxidSystem` is based on the Bilger's
# definition of the mixture fraction. That is, it is possible for the value
# of the mixture fraction value to be < 0 or > 1.

fo_system = mixutil.FuelOxidSystem(
    fuel_mixture=fuel, oxid_mixture=air, added={}, products=["CO2", "H2O", "N2"]
)
# calculate the mixture fraction value of the stoichiometric mixture without
# running the opposed-flow flame simulation.
mixfrac_stoi = fo_system.get_stoichiometric_mixture_fraction()
print(f"Stoichiometric mixture fraction: {mixfrac_stoi}")

##################################################
# Instantiate the opposed-flow flame model
# ================================================
# Set up the *opposed-flow flame* model by using the stream
# representing the "fuel" mixture at the origin. The "oxidizer" inlet
# is added to the ``OpposedFlame`` object later by using the
# ``set_oxidizer_inlet`` method.
# There are many options and parameters related to the treatment of
# the species boundary condition, the transport properties. All the
# available options and parameters are described in the *Chemkin Input* manual.
#
# .. note::
#   The parameter used to instantiate the ``OpposedFlame`` is
#   the stream representing the "fuel" inlet at x = 0.
#

diffusion_flame = Flame(fuel, label="opposed_flame")

#################################
# Configure the opposed flame
# ===============================
# Use the ``set_oxidizer_inlet`` method to specify the "oxidizer"
# stream at the opposite end of the separation gap. The distance
# between the two opposing inlets is defined by the ``end_position`` method.
# The ``end_poistion`` is a required input as it defines the length of
# the calculation domain.
# Typically, the length of the calculation domain is less than 10 [cm].
#
# The opposed-flow flame model will set up a *flame zone* to improve the convergence
# performance. The center location of this "estimated" *flame zone* can be given by the
# ``set_reaction_zone_center``, and the width of the *flame zone* is defined by the
# ``set_reaction_zone_width``. The temperature and the gas species profiles are
# assumed to vary linearly from the inlets and plateaued inside the *flame zone*.
# The gas temperature value in the *flame zone* is specified by the
# ``set_max_flame_temperature()`` method (or 2200.0 [K] by default).
# The gas composition in the *flame zone* is set by the equilibrium composition
# of the mixture of the "fuel" and the "oxidizer" streams at the
# given "maximum flame temperature".
#
# Alternatively, a different temperature profile can be set up by using
# the ``setprofile()`` method to replace the default "plateau" profile.
#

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

###############################################
# Set up initial mesh and grid adaption options
# =============================================
# The opposed-flow flame models provides several methods to set up the initial
# mesh.  Here a uniform mesh of 26 grid points is used at the start of the simulation.
# The flame models would add more grid points to where they are needed as
# determined by the solution quality parameters specified by
# the ``set_solution_quality()`` method.
#
# .. note::
#   There are two ways to set up the initial mesh for the opposed-flow flame
#   calculations:
#
#   1. ``set_numb_grid_points`` method to create a uniform mesh of the given number
#       of grid points.
#
#   2. ``set_grid_profile`` method to specify the initial grid point profile.
#

# set the initial mesh to 26 uniformly distributed grid points
diffusion_flame.set_numb_grid_points(26)
# set the maximum total number of grid points allowed in the calculation (optional)
diffusion_flame.set_max_grid_points(250)
# maximum number of grid points can be added during each grid adaption event (optional)
diffusion_flame.set_max_adaptive_points(5)
# set the maximum values of the grdient and the curvature
# of the solution profiles (optional)
diffusion_flame.set_solution_quality(gradient=0.1, curvature=0.3)

#################################
# Set transport property options
# ===============================
# Ansys Chemkin offers three methods for computing mixture properties:
#
# - **Mixture averaged**
# - **Multi-component**
# - **Constant Lewis number**
#
# When the system pressure is not too low, the mixture averaged method should
# be adequate.
# The multi-component method, although it is slightly more accurate, makes
# the simulation time longer and is harder to converge. Using the constant Lewis number
# method implies that all the species would have the same transport properties.
# Include the thermal diffusion effect, when there are large
# amount of light species (molecular weight < 5.0).
#

# use the mixture averaged formulism to evaluate the mixture transport properties
diffusion_flame.use_mixture_averaged_transport()
# use the multi-component formulism to evaluate the mixture transport properties
# diffusion_flame.use_multicomponent_transport()
# do NOT include the thermal diffusion effect
diffusion_flame.use_thermal_diffusion(mode=False)

#########################################
# Set species composition boundary option
# =======================================
# There two types of boundary condition treatments for the species composition
# available from the premixed flame models: ``comp`` and ``flux``. You can find
# the descriptions of these two treatments in the *Chemkin Input* manual.

# specific the species composition boundary treatment ('comp' or 'flux')
# use 'flux' to keep the net species mass fluxes the same as given by
# the "inlet streams".
diffusion_flame.set_species_boundary_types(mode="flux")

############################
# Set solver parameters
# ==========================
# The steady state solver parameters for the opposed-flow flame model are
# optional because all the solver parameters have their own default values.
# Change the solver parameters when the flame simulation does not converge
# with the default settings.
#

# reset the tolerances in the steady-state solver (optional)
diffusion_flame.steady_state_tolerances = (1.0e-9, 1.0e-5)
diffusion_flame.time_stepping_tolerances = (1.0e-6, 1.0e-4)

##########################################
# Run the opposed-flow flame simulation
# ========================================
# Use the ``run()`` method to run the opposed-flow flame model.
# After the calculation concludes successfully, use the ``process_solution()`` method
# to postprocess the solutions. You can create other property profiles by
# looping through the solution streams by using proper ``Mixture`` methods.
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

#############################################
# Postprocess the opposed-flow flame results
# ===========================================
# The post-processing step will parse the solution and package the solution values
# at each time point into a streams. There are two ways to access
# the solution profiles:
#
#   1. the raw solution profiles (value as a function of time) are available for
#   "distance", "temperature", and species "mass fractions";
#
#   2. the streams that permit the use of all property and rate utilities to extract
#   information such as viscosity, density, and mole fractions.
#
# You can use the ``get_solution_variable_profile()`` method to get the raw solution
# profiles. Solution streams are accessed using either
# the ``get_solution_stream_at_grid()`` method for the solution stream at the given
# grid point or the ``get_solution_stream()`` method for the solution stream at
# the given location. (In this case, the stream is constructed by interpolation.)
#
# .. note::
#   - Use the ``get_solution_size()`` to get the number of grid pints in the
#     solution profiles before creating the arrays.
#   - The ``mass_flowrate`` from the solution streams is actually the *mass flux*
#     [g/cm\ :sup:`2`\ -sec].
#     It can used to derive the velocity at the corresponding location by dividing
#     it by the local gas mixture density [g/cm\ :sup:`3`\ ].
#   - In addition to the usual raw solution profiles such as "distance",
#     "temperature" and species mass fractions, the opposed-flow flame model
#     provides solution profiles for the velocities ("axial_velocity" and
#     "radial_velocity_gradient") and the mixture fraction ("mixture_fraction").
#   - The existence of two separated flames can be by shown by plotting
#     the heat release rate or the concentrations of radical species found typically
#     in hydrocarbon flames.
#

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

###############################################
# Plot the opposed-flow flame solution profiles
# =============================================
# Plot the solution profiles of the opposed-flow flame.
#
# .. note ::
#   You can get profiles of the thermodynamic and the transport properties
#   by applying ``Mixture`` utility methods to the solution streams.
#
plt.subplots(2, 2, sharex="col", figsize=(12, 6))
plt.subplot(221)
plt.plot(mesh, mfprofile, "m-")
plt.hlines(
    y=mixfrac_stoi,
    xmin=0.0,
    xmax=flame_location,
    color="black",
    linestyle=":",
    linewidth=1,
    label="Stoichiometric",
)
plt.axvline(x=flame_location, color="black", linestyle="-.", linewidth=1, label="Flame")
plt.legend()
plt.ylabel("Mixture Fraction [-]")
plt.subplot(222)
plt.plot(mesh, velprofile, "b-")
plt.axvline(x=flame_location, color="black", linestyle="-.", linewidth=1, label="Flame")
plt.ylabel("Axial Velocity [cm/sec]")
plt.subplot(223)
plt.plot(mesh, tempprofile, "r-")
plt.axvline(x=flame_location, color="black", linestyle="-.", linewidth=1, label="Flame")
plt.ylabel("Temperature [K]")
plt.xlabel("Distance [cm]")
plt.subplot(224)
plt.plot(mesh, h2o2profile, "g-")
plt.axvline(x=flame_location, color="black", linestyle="-.", linewidth=1, label="Flame")
plt.ylabel("H2O2 Mass Fraction [-]")
plt.xlabel("Distance [cm]")

# clean up
ck.done()

# plot results
if interactive:
    plt.show()
else:
    plt.savefig("plot_diffusion_flame_system.png", bbox_inches="tight")
