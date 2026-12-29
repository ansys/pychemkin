# Copyright (c) 2026 Synopsys, Inc. and ANSYS, Inc. and/or its affiliates.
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

"""Alternative methods to form mixtures."""

# PyChemkin provides a set of mixture utilities for combusible gas mixtures,
# enabling the creation of new mixtures from the given fuel and oxidizer ones.
# This example shows how to use these utilities to handle the fuel and oxidizer mixtures
# for combustion simulations.

################################################
# Import PyChemkin packages and start the logger
# ==============================================
# Import the PyChemkin packages, check the working directory, and start
# the logger in verbose mode.

from pathlib import Path

import numpy as np

import ansys.chemkin.core as ck  # Chemkin
import ansys.chemkin.core.combustion_mixture_utilities as mixutil
from ansys.chemkin.core.logger import logger
from ansys.chemkin.core.mixture import Mixture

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

########################
# Create a chemistry set
# ======================
# Load the GRI 3.0 mechanism and its associated data files,
# which come with the standard Ansys Chemkin installation
# in the ``/reaction/data`` directory.

# set mechanism directory (the default Chemkin mechanism data directory)
data_dir = Path(ck.ansys_dir) / "reaction" / "data"
mechanism_dir = data_dir
# create a chemistry set based on GRI 3.0
MyGasMech = ck.Chemistry(label="GRI 3.0")
# set mechanism input files
# including the full file path is recommended
MyGasMech.chemfile = str(mechanism_dir / "grimech30_chem.inp")
MyGasMech.thermfile = str(mechanism_dir / "grimech30_thermo.dat")
# transport data is not needed

##############################
# Preprocess the chemistry set
# ============================
# Preprocess the mechanism files to prepare the chemistry set.

# preprocess the mechanism files
_ = MyGasMech.preprocess()

#####################
# Set up gas mixtures
# ===================
# Set up gas mixtures based on the species in this chemistry set.
# Use the equivalence ratio method to set up the combustible mixture
# so that you can easily change the mixture composition by assigning a
# different equivalence ratio value.


#######################
# Create a fuel mixture
# =====================
# Create a fuel mixture of 100% methane.
#
# .. note::
#   Mixture pressures are not specified here because they are not required
#   by the calculations. The mixing process assumes a fixed pressure,
#   meaning that the mixtures are at the same pressure.

fuel = Mixture(MyGasMech)
# set mole fraction
fuel.x = [("CH4", 1.0)]
fuel.temperature = 300.0
fuel.pressure = ck.P_ATM

#######################
# Create an air mixture
# =====================
# Create an air mixture of oxygen and nitrogen.

air = Mixture(MyGasMech)
# set mole fraction
air.x = [("O2", 0.21), ("N2", 0.79)]
air.temperature = 300.0
air.pressure = ck.P_ATM

# fully burnt products from methane and air
products = ["CO2", "H2O", "N2"]
# any additives
# additives = {}
additives = {"AR": 0.1}

##########################################
# Create a fuel-oxidizer combustion system
# ========================================
# A fuel-oxidizer combustion system consists of a full parts.
# Fully defined fuel and oxidizer `Mixture` objects are required, so is the
# list of the symbols of the fully burnt product species.
# If there are additive inert species to be added to the final
# premixed fuel-oxidizer mixture, you can define it as a (symbol, mole fraction)
# dictionary.
#
combustible_system = mixutil.FuelOxidSystem(
    fuel_mixture=fuel, oxid_mixture=air, added=additives, products=products
)

##############################################################
# Use combustion mixture utilities to create premixed mixtures
# ============================================================
# Once the fuel-oxidizer mixture system is instantiated, you can use those mixture
# utilities provided by the object to create premixed mixtures in different ways.
# You can create a combustible mixture by the equivalence ratio or by the
# oxidizer/fuel mass ratio. You can calculate the mixture fraction value of the
# stoichiometric mixture. The mixture fraction here is computed based on Bilger's
# definition.
stoi_mole_fraction = combustible_system.get_mole_frac_stoichiometric()
# create a `stoi_mixture` with the properties of the `air` and the stoichiometric
# composition.
stoi_mixture = Mixture(MyGasMech)
stoi_mixture.x = stoi_mole_fraction
stoi_mixture.pressure = air.pressure
stoi_mixture.temperature = air.temperature

# create the same stoichiometric mixture by setting equivalence ratio = 1

sec_stoi_mole_fraction = combustible_system.get_mole_frac_equivalence_ratio(
    equivalenceratio=1.0
)
error_1 = sum(
    [
        abs(stoi_mole_fraction[s] - sec_stoi_mole_fraction[s])
        for s in range(MyGasMech.kk)
    ]
)
# create yet another stoichiometric mixture by using the oxidizer-fuel mass ratio
of_ratio = 17.2
third_stoi_mole_fraction = combustible_system.get_mole_frac_oxid_fuel_ratio(
    of_ratio=of_ratio
)
error_2 = sum(
    [
        abs(stoi_mole_fraction[s] - third_stoi_mole_fraction[s])
        for s in range(MyGasMech.kk)
    ]
)

print(f"Absolute error between stoichiometric and second mixture: {error_1:f}")
print(f"Absolute error between stoichiometric and third mixture: {error_2:f}\n")

# compute the mixture fraction value of the stoichiometric mixture
bilger_ox = combustible_system.calculate_bilger_parameter(air.x)
print(f"Bilger parameter for the oxidizer (air) is {bilger_ox}")
bilger_fuel = combustible_system.calculate_bilger_parameter(fuel.x)
print(f"Bilger parameter for the fuel (methane) is {bilger_fuel}")
bilger_stoi = combustible_system.calculate_bilger_parameter(stoi_mole_fraction)
print(f"Bilger parameter for the stoichiometric mixture is {bilger_stoi}")
mixfrac_stoi = combustible_system.get_mixture_fraction(stoi_mole_fraction)
print(f"The mixture fraction of the stoichiometric mixture is {mixfrac_stoi}\n")

##############################################
# Display information for the premixed mixture
# ============================================
# Use the ``list_composition()`` method with ``mode="mass"`` to display
# the mass composition. Also display the molar composition of the three
# stoichiometricmixtures for verification.

# list molar composition
stoi_mixture.list_composition(mode="mass")
# show the mixture temperatures
print(f"The stoichiometric mixture temperature is  {stoi_mixture.temperature} [K].")
print(f"The stoichiometric mixture composition:\n {stoi_mixture.x}")

# clean up
ck.done()

# return results for comparisons
resultfile = Path(current_dir) / "mixtureutilities.result"
results = {}
results["state-bilger_fuel"] = bilger_fuel
results["state-bilger_ox"] = bilger_ox
results["state-bilger_stoi"] = bilger_stoi
results["state-stoi_mixture_fraction"] = mixfrac_stoi
results["species-mole_fraction"] = stoi_mixture.x.tolist()
#
r = resultfile.open(mode="w")
r.write("{\n")
for k, v in results.items():
    r.write(f'"{k}": {v},\n')
r.write("}\n")
r.close()
