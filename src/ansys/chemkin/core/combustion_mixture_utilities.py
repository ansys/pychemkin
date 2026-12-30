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

"""Utilities for combustible fuel-oxidizer mixture configurations."""

from ctypes import c_int
from typing import Union

import numpy as np
import numpy.typing as npt

from ansys.chemkin.core.color import Color
from ansys.chemkin.core.mixture import (
    Mixture,
    _require_validated_mixture_pair,
    calculate_stoichiometrics,
)
from ansys.chemkin.core.utilities import (
    error_and_exit,
    log_error_message,
)
from ansys.chemkin.core.validation import (
    validate_fraction_arrays,
    validate_minimum_value,
)


class FuelOxidSystem:
    """A fuel-oxidizer system with optional additives."""

    def __init__(
        self,
        fuel_mixture: Mixture,
        oxid_mixture: Mixture,
        added: dict[str, float],
        products: list[str],
    ):
        """Initialize the fuel-oxidizer system with optional additives.

        Parameters
        ----------
        fuel_mixture : Mixture
            The fuel mixture.
        oxid_mixture : Mixture
            The oxidizer mixture.
        added : dict[str, float]
            Dictionary of additive species and their mole fractions.
        products : list[str]
            List of complete combustion product species symbols.

        """
        # validate the mixtures
        _require_validated_mixture_pair(fuel_mixture, oxid_mixture)

        # store the fuel and the oxidizer mixtures
        self.fuel_mixture = fuel_mixture
        self.oxid_mixture = oxid_mixture
        # get mixture information
        # chemistry set
        self._chem_set = fuel_mixture._chem_set
        self._transport_data = fuel_mixture._chem_set.verify_transport_data()
        # chemistry set index
        self._chemset_index = c_int(self._chem_set.chemid)
        self._kk = self._chem_set.kk  # number of gas species
        self._ii_gas = self._chem_set.ii_gas  # number of gas-phase reactions
        self._specieslist: list[str] = self._chem_set.species_symbols
        self._species_index_map = {
            symbol: index for index, symbol in enumerate(self._specieslist)
        }
        self._wt = self._chem_set.wt

        # check fuel and oxidizer elements
        if self._chem_set._elements.get("O", -1) < 0:
            # check lower case
            if self._chem_set._elements.get("o", -1) < 0:
                msg = [
                    Color.PURPLE,
                    "Oxygen element not found in the mechanism.",
                    Color.END,
                ]
                error_and_exit(msg)
            else:
                self.oxygen_index = self._chem_set.get_elemindex("o")
                self.carbon_index = self._chem_set.get_elemindex("c")
                self.hydrogen_index = self._chem_set.get_elemindex("h")
        else:
            self.oxygen_index = self._chem_set.get_elemindex("O")
            self.carbon_index = self._chem_set.get_elemindex("C")
            self.hydrogen_index = self._chem_set.get_elemindex("H")
        if self.carbon_index < 0 and self.hydrogen_index < 0:
            msg = [
                Color.PURPLE,
                "No carbon or hydrogen elements found in the mechanism.",
                Color.END,
            ]
            error_and_exit(msg)

        # check product species
        self.numb_prods = len(products)
        if self.numb_prods == 0:
            msg = [
                Color.PURPLE,
                "complete combustion products must be provided.",
                Color.END,
            ]
            error_and_exit(msg)
        else:
            # find product species index
            self.prod_index = np.zeros(self.numb_prods, dtype=np.int32)
            j = 0
            for j, s in enumerate(products):
                self.prod_index[j] = self._chem_set.get_specindex(s)

        # find sum of additives fraction
        self.numb_added_spec = len(added.keys())
        self.add_molefrac = np.zeros(self._kk, dtype=np.double)
        threshold = 1.0e-12
        self.sum_added = 0.0e0

        if self.numb_added_spec > 0:
            # remove tiny mole fraction values
            for s, mol in added.items():
                i = self._species_index_map[s]
                self.add_molefrac[i] = mol
                if self.add_molefrac[i] < threshold:
                    self.add_molefrac[i] = 0.0e0

            self.sum_added = np.sum(self.add_molefrac)
            if self.sum_added >= 1.0e0:
                msg = [
                    Color.PURPLE,
                    "Sum of additives mole fractions must be less than 1.",
                    Color.END,
                ]
                error_and_exit(msg)
        #
        self.beta_f: Union[float, None] = None
        self.beta_o: Union[float, None] = None
        # identify the fuel species
        self._numb_fuel_spec = 0
        self._fuel_species = []
        for k, m in enumerate(self.fuel_mixture.x):
            if m > 1.0e-10:
                self._fuel_species.append(k)
        self._numb_fuel_spec = len(self._fuel_species)
        # identify the oxidizer species
        self._numb_oxid_spec = 0
        self._oxid_species = []
        for k, m in enumerate(self.oxid_mixture.x):
            if m > 1.0e-10:
                self._oxid_species.append(k)
        self._numb_oxid_spec = len(self._oxid_species)

    def get_mole_frac_equivalence_ratio(self, equivalenceratio: float) -> np.ndarray:
        """Calculate the mole fractions of the fuel-oxidizer mixture.

        Parameters
        ----------
        equivalenceratio: float, optional
            The equivalence ratio of the fuel-oxidizer mixture.

        Returns
        -------
        mole_frac
            Array of mole fractions for each species for given equivalence ratio.

        """
        # check
        validate_minimum_value(equivalenceratio, 1.0e-10, "equivalence ratio must > 0.")
        mole_frac = np.zeros(self._kk, dtype=np.double)
        # find the stoichiometric coefficients assuming complete combustion
        alpha, nu = calculate_stoichiometrics(
            self._chem_set, self.fuel_mixture.x, self.oxid_mixture.x, self.prod_index
        )
        if alpha <= 0.0e0 or nu[0] == 0:
            msg = [
                Color.PURPLE,
                "failed to find the stoichiometric coefficients.",
                Color.END,
            ]
            log_error_message(msg)
            return 1
        # find the fuel-oxidizer mixture molar composition
        mole_frac = np.zeros(self._kk, dtype=np.double)
        mole_frac = equivalenceratio * self.fuel_mixture.x + alpha * self.oxid_mixture.x
        # normalize the mole fractions
        sumx = np.sum(mole_frac)
        if sumx > 0.0e0:
            ratio = (1.0e0 - self.sum_added) / sumx
            mole_frac *= ratio
            # include additives fractions
            if self.numb_added_spec > 0:
                mole_frac += self.add_molefrac
            return mole_frac
        else:
            msg = [
                Color.PURPLE,
                "failed to find the stoichiometric composition.",
                Color.END,
            ]
            error_and_exit(msg)

    def get_mole_frac_stoichiometric(self) -> np.ndarray:
        """Calculate the stoichiometric mole fractions of the fuel-oxidizer mixture.

        Returns
        -------
        mole_frac
            Array of stoichiometric mole fractions for each species.

        """
        return self.get_mole_frac_equivalence_ratio(1.0e0)

    def get_mole_frac_oxid_fuel_ratio(self, of_ratio: float) -> np.ndarray:
        """Calculate the mole fractions of the fuel-oxidizer mixture given O/F ratio.

        Parameters
        ----------
        of_ratio: float
            The oxidizer-fuel mass ratio.

        Returns
        -------
        mole_frac
            Array of mole fractions for each species for given oxidizer-fuel mass ratio.

        """
        validate_minimum_value(of_ratio, 1.0e-10, "oxidizer-fuel mass ratio must > 0.")
        # fuel and oxidizer mixture properties
        fuel_wtm = self.fuel_mixture.wtm
        oxid_wtm = self.oxid_mixture.wtm
        fuel_mole = 1.0e0 / fuel_wtm
        oxid_mole = of_ratio / oxid_wtm
        total_mole = fuel_mole + oxid_mole
        # find the fuel-oxidizer mixture molar composition
        mole_frac = np.zeros(self._kk, dtype=np.double)
        for k in range(self._kk):
            mole_frac[k] = (
                fuel_mole * self.fuel_mixture.x[k] + oxid_mole * self.oxid_mixture.x[k]
            )
        mole_frac /= total_mole
        # normalize the mole fractions
        sumx = np.sum(mole_frac)
        if sumx > 0.0e0:
            ratio = (1.0e0 - self.sum_added) / sumx
            mole_frac *= ratio
            # include additives fractions
            if self.numb_added_spec > 0:
                mole_frac += self.add_molefrac
            return mole_frac
        else:
            msg = [
                Color.PURPLE,
                "failed to find the stoichiometric coefficients.",
                Color.END,
            ]
            error_and_exit(msg)

    def calculate_bilger_parameter(self, mole_frac: np.ndarray) -> float:
        """Calculate the Bilger's coupling functions of the mixture.

        Parameters
        ----------
        mole_frac: np.ndarray
            Array of mole fractions for the mixture.

        Returns
        -------
        bilger_parameter: float
            The Bilger parameter value for the mixture.

        """
        # check
        _ = validate_fraction_arrays(mole_frac, self._wt, "mole")
        # Bilger's parameter calculation based on the mixture composition
        bilger_parameter = 0.0
        beta_c = 0.0
        beta_h = 0.0
        beta_o = 0.0
        mean_mole_mass = 0.0e0
        for k in range(self._kk):
            mean_mole_mass += mole_frac[k] * self._wt[k]
            if self.carbon_index > 0:
                c_count = self._chem_set.species_composition(self.carbon_index, k)
                if c_count > 0:
                    beta_c += float(c_count) * mole_frac[k]
            if self.hydrogen_index > 0:
                h_count = self._chem_set.species_composition(self.hydrogen_index, k)
                if h_count > 0:
                    beta_h += float(h_count) * mole_frac[k]

            o_count = self._chem_set.species_composition(self.oxygen_index, k)
            if o_count > 0:
                beta_o += float(o_count) * mole_frac[k]
        bilger_parameter = (2.0e0 * beta_c + 0.5e0 * beta_h - beta_o) / mean_mole_mass
        return bilger_parameter

    def get_stoichiometric_mixture_fraction(self) -> float:
        """Calculate the stoichiometric mixture fraction for the fuel-oxidizer pair.

        Returns
        -------
        mixfrac_stoi: float
            The stoichiometric mixture fraction.

        """
        # check
        if self.beta_o is None:
            self.beta_o = self.calculate_bilger_parameter(self.oxid_mixture.x)
        if self.beta_f is None:
            self.beta_f = self.calculate_bilger_parameter(self.fuel_mixture.x)

        mixfrac_stoi = -self.beta_o / (self.beta_f - self.beta_o)
        return mixfrac_stoi

    def get_mixture_fraction(self, mole_frac: np.ndarray) -> float:
        """Calculate the mixture fraction for the given mixture composition.

        Parameters
        ----------
        mole_frac: np.ndarray
            Array of mole fractions for the mixture.

        Returns
        -------
        mixfrac: float
            The mixture fraction.

        """
        if self.beta_o is None:
            self.beta_o = self.calculate_bilger_parameter(self.oxid_mixture.x)
        if self.beta_f is None:
            self.beta_f = self.calculate_bilger_parameter(self.fuel_mixture.x)

        beta = self.calculate_bilger_parameter(mole_frac)
        mixfrac = (beta - self.beta_o) / (self.beta_f - self.beta_o)
        return mixfrac

    def get_mixture_frac_diffusivity(
        self,
        pres: float = -1.0e0,
        temp: float = -1.0e0,
        mole_frac: npt.ndarray[np.double] | None = None,
    ) -> float:
        """Calculate the mixture fraction diffusivity for the given mixture composition.

        Parameters
        ----------
        pres: float, optional. Default is the fuel mixture pressure.
            Pressure of the mixture [dynes/cm2].
        temp: float, optional. Default is the fuel mixture temperature.
            Temperature of the mixture [K].
        mole_frac: np.ndarray, optional. Default is the fuel mixture mole fractions.
            Array of mole fractions for the mixture.

        Returns
        -------
        diff: float
            The mixture fraction diffusivity [cm2/sec].

        """
        # check transport data
        if not self._transport_data:
            msg = [Color.PURPLE, "Transport data not available.", Color.END]
            log_error_message(msg)
            exit()
        # set up a temporary mixture object
        this_mixture = Mixture(self._chem_set)
        if mole_frac is None:
            this_mixture.x = self.fuel_mixture.x
        else:
            # check mole fraction input
            if len(mole_frac) != self._kk:
                msg = [
                    Color.PURPLE,
                    "Incompatible mole fraction array length.",
                    "\n",
                    "The number of species should be",
                    str(self._kk),
                    Color.END,
                ]
                log_error_message(msg)
                exit()
            this_mixture.x = mole_frac
        if temp < 2.0e2:
            this_mixture.temperature = self.fuel_mixture.temperature
        else:
            this_mixture.temperature = temp
        if pres < 0.0e0:
            this_mixture.pressure = self.fuel_mixture.pressure
        else:
            this_mixture.pressure = pres
        # get the mixture-average diffusion coefficients
        diffusion_coeffs = this_mixture.mixture_diffusion_coeffs()
        # compute the mixture fraction diffusivity from
        # the molar weighted mixture-averaged diffusivities of
        # the fuel mixture
        sumdiff = 0.0e0
        sumx = 0.0e0
        for i in self._fuel_species:
            diff = diffusion_coeffs[i]
            sumdiff += self.fuel_mixture.x[i] * diff
            sumx += self.fuel_mixture.x[i]
        # clean up the temporary mixture object
        del this_mixture
        return sumdiff / sumx if sumx > 0.0e0 else 0.0e0
