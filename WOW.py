######################################################################
# Directory configuration.
# Defaults assume the layout  <parent>/WOW (this repo) and <parent>/eq36 (39alpha
# EQ3/6 build). Override with environment variables WOW_EQ36_BIN_DIR, WOW_EQ36_DB_DIR,
# WOW_MEEMUM.
import os as _os
main_directory = _os.path.dirname(_os.path.abspath(__file__)) + "/"
_parent = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))) + "/"
eq36_bin_directory = _os.environ.get("WOW_EQ36_BIN_DIR", _parent + "eq36/build/release/")
eq36_db_directory = _os.environ.get("WOW_EQ36_DB_DIR", main_directory + "aqueous/eq3_6/db/alphja39DBs/")

# Perple_X: the MEEMUM executable and its data files
_perplex_data = main_directory + "rock/Rcrust/data/"
# Native Apple Silicon build of Perple_X 6.9.0 (needs libquadmath.0.dylib beside it).
# The x86_64 build of 6.9.1 used for the 2025 paper is "meemum" in the same folder
# (runs under Rosetta, ~5x slower; slightly different minor mineralogy).
perplex_meemum = _os.environ.get("WOW_MEEMUM", _perplex_data + "meemum690")
perplex_files = {
    "thermo": _perplex_data + "DEW17HP622ver_elements_687_20191107.dat",
    "solution": _perplex_data + "solution_model_690.dat",
    "options": _perplex_data + "perplex_option_687_20191118_v15.dat",
}

# Water-rock equilibrium with EQ3/6 ("leaching"). When on, every time a rock cell's EQ3/6
# calculation runs, its pore water is equilibrated with its rock and the dissolved amount
# of every element except H and O (which are the water itself) is set to the EQ3/6 result,
# moving the difference between rock and water. Those elements then stay dissolved when
# Perple_X re-equilibrates the rock (see is_dissolved_only). Ice that melts in a rock cell
# picks up its solutes this way.
eq36_leaching = True

# Perple_X phases that do not react with water at these conditions: left out of the rock
# that EQ3/6 equilibrates with the pore water (graphite is also suppressed in EQ3/6).
eq36_inert_phases = {"gph"}

# Water:rock mass ratio of that equilibrium: each kg of pore water reacts with 1/ratio kg
# of the cell's rock (all of it if the cell has less). Placeholder value, to be refined.
water_rock_ratio = 1.0

# EQ3/6 runs for a cell only after a significant change since its last EQ3/6 calculation:
# temperature (K), pressure (fraction), or the mass fraction of an element in the rock or of
# a native (not leached) solute in the water (relative change; only elements making up at
# least min_fraction of the rock or water count). Leached solutes are left out: mixing
# spreads them between cells every step, which would retrigger every wet cell.
eq36_trigger = {"T": 5.0, "P": 0.05, "composition": 0.10, "min_fraction": 1e-4}
# Why EQ3/6 was triggered (diagnostic counts: "first", "T", "P", "water:<el>", "rock:<el>")
import collections as _collections
eq36_trigger_counts = _collections.Counter()

# Liquid water below the lower temperature limit of the EQ3/6 database (0 °C) but at or
# above eq36_min_temperature (K) is calculated at that limit (an extrapolation; counted as
# "clamped" in eq36_skip_counts). Colder water gets no aqueous chemistry ("cold"; needs a
# low-temperature brine model, see KNOWN_ISSUES.md), nor does water above the database's
# upper limit ("hot"). A skipped cell's previous results are cleared, and it is
# calculated as soon as it is back in range.
eq36_min_temperature = 263.0
# Cell-steps where EQ3/6 ran at the clamped temperature or was skipped, by kind and cell
# type ("clamped:fluid", "cold:fluid", "hot:rock", ...)
eq36_skip_counts = _collections.Counter()

# Elements that stay dissolved in pore water when Perple_X re-equilibrates a rock cell
# (Perple_X's molecular fluid cannot carry them; they would otherwise be precipitated
# into the rock, e.g. Cl as halite).
dissolved_only_elements = {"Cl"}

# A rock cell becomes MIXED (the seafloor cell: rock, its pore water, and the bottom of the
# ocean) when its water beyond what its pores hold (see gridCell.pore_capacity) is more than
# this fraction of the cell's mass. Its ocean part convects with the ocean, so the cell is
# held at the ocean's temperature (the same 273.15 K cap as ocean cells) and conducts heat
# through its rock part only.
mixed_cell_min_ocean_fraction = 0.1

# Hydrothermal heat transport: convection of pore water in a porous, water-filled rock layer
# (contiguous rock cells with porosity > 0, liquid pore water and T > 273.15 K, up to the
# seafloor), parameterized in 1D by multiplying the layer's conductivity by a Nusselt number
# Nu = max(1, (Ra / Ra_crit)^exponent) with the porous-medium Rayleigh number
#   Ra = rho_w g alpha_w K H dT / (mu_w kappa_m),  kappa_m = k_rock / (rho_w c_w),
# H and dT the layer's thickness and the temperature difference across it (to the cell
# above the layer), water properties at the layer's mean temperature, g at its mid-depth.
# Energy is conserved (finite-volume conduction); the time step stays set by the material
# conductivity. permeability (m^2) is a parameter (run_case.py --permeability): published
# estimates for Ceres and Enceladus span ~1e-16 to 1e-12; the default is the low end.
hydrothermal = True
hydrothermal_params = {"permeability": 1e-16, "Ra_crit": 4 * 3.141592653589793**2, "exponent": 1.0}


def water_viscosity(T):
    """Dynamic viscosity of liquid water (Pa s), Vogel fit, ~273-600 K"""
    return 2.414e-5 * 10 ** (247.8 / (max(T, 274.0) - 140.0))


# Thermal expansivity of liquid water (1/K) at saturation pressure (IAPWS-95 values)
_ALPHA_T = (273.15, 277.13, 293.15, 323.15, 373.15, 423.15, 473.15, 523.15, 573.15, 623.15)
_ALPHA_V = (-6.8e-5, 0.0, 2.07e-4, 4.57e-4, 7.52e-4, 1.02e-3, 1.35e-3, 1.95e-3, 3.3e-3, 7.5e-3)


def water_expansivity(T):
    """Thermal expansivity of liquid water (1/K), interpolated in _ALPHA_T/_ALPHA_V"""
    return float(np.interp(T, _ALPHA_T, _ALPHA_V))


# Heat conduction: "finite_volume" (conservative, any cell thicknesses; see
# thermal/thermalConduction.py and regression/test_conduction.py) or "legacy" (the original
# scheme, consistent only for equal cell thicknesses)
conduction_scheme = "finite_volume"

# Time step (thermal/thermalConduction.py): early_time_step_myr before 5 Myr, then the
# explicit scheme's stability limit (cell thickness^2 / diffusivity / 3) times
# time_step_factor. The finite-volume scheme is implicit, so the factor can be above 1; the
# limit scales with cell thickness^2, so to keep nr = 50's steps at nr = 100 use 4. None:
# the original 0.1 Myr.
early_time_step_myr = None
time_step_factor = 1.0

# Perple_X input noise (rock/perplex.py), to measure how the model amplifies MEEMUM's
# numerical noise: with a seed (integer), every temperature, pressure and element amount
# sent to MEEMUM is multiplied by 1 + perplex_noise * u, u uniform in [-1, 1]. The u depend
# only on the seed and the inputs, so a run is reproducible for any number of workers.
# None: off.
perplex_noise_seed = None
perplex_noise = 1e-12

# Heat moves with material when matTrans.differentiate moves rock and water between cells
# (Planet.move_material_heat): each cell's temperature is set from the heat of what it
# received. Only net movement of rock and water carries heat; the mixing of dissolved
# species between pore water and the ocean (pore_mixing_timescale_yr) does not. False keeps each cell's temperature (the original behaviour, which does not
# conserve energy).
move_heat_with_material = True

# Physical terms of the energy budget (Planet.energy_log); all other terms are residuals
ENERGY_PHYSICAL_TERMS = ("radiogenic", "latent_reaction", "latent_melt", "latent_freeze",
                         "latent_copied", "surface_conduction", "surface_ocean_cap")

# Exchange between pore water and the ocean: each step, every cell's pore water swaps a
# fraction 1 - exp(-dt / tau) of itself with the ocean (tau in years). 0 = all water in
# the body is mixed to one composition every step (the original behaviour).
pore_mixing_timescale_yr = 0.0

# 40K/K mass ratio at present (used to set up the 40K abundance; see run_case.py)
k40_k_ratio_today = 0.0119 / 100

# Radioisotopes that follow a parent element tracked in the compositions. When the parent
# is present, initialize_comp turns the isotope's initial abundance into a fixed fraction
# of the parent (at CAI formation). Every step a cell's isotope is then its parent
# element mass (rock + water + ice) times that fraction times radioactive decay, so the
# heat goes wherever the element goes and isotope inventories are conserved exactly.
isotope_parents = {"K40": "K", "Al26": "Al", "U235": "U", "U238": "U", "Th232": "Th"}

# Elements that always stay with the rock: never sent to Perple_X or EQ3/6 (and not part
# of their normalisation), never dissolved; they move only when rock moves.
rock_bound_elements = {"IOM", "U", "Th"}

# Macromolecular organic matter. Its C, H, N, O and S are stored in the rock under their own
# keys ("C_org", ...), which are rock-bound: inert, never seen by Perple_X or EQ3/6, moving
# only with the rock, until organic chemistry (kinetic, not equilibrium) is implemented.
# The mass-balance check tracks each key separately, so organic C and inorganic C are each
# conserved. Default: 57% of the rock's C (CI: ~2 wt% organic C of ~3.5 wt% bulk C) with the
# atomic composition of Orgueil insoluble organic matter, C100 H58.8 N3.3 O18.3 (Alexander
# et al. 2007), S 4.5 per 100 C (midrange of 2-7, Alexander et al. 2010).
ORGANIC_SUFFIX = "_org"
organic_c_fraction = 0.57
organic_formula = {"C": 100.0, "H": 58.8, "N": 3.3, "O": 18.3, "S": 4.5}
# Temporary physical properties of organic matter (kerogen/coal-like), constant in P and T
organic_properties = {"density": 1400.0, "heat_capacity": 1300.0, "conductivity": 0.3}
_ORG_MOLAR_MASS = {"C": 12.011, "H": 1.008, "N": 14.007, "O": 15.999, "S": 32.06}
for _e in organic_formula:
    rock_bound_elements.add(_e + ORGANIC_SUFFIX)


def is_organic(key):
    return key.endswith(ORGANIC_SUFFIX)


def element_of(key):
    """Chemical element of a composition key ("C_org" -> "C", "Na_lch" -> "Na")"""
    if is_organic(key):
        return key[:-len(ORGANIC_SUFFIX)]
    return base_element(key)


# Leaching ledger: the part of a dissolved element that the water leached from the rock is
# stored in the water (and in ice, if it freezes) under "<element>_lch", so it moves with the
# water through transport, mixing and freezing. See gridCell.leach.
LEACHED_SUFFIX = "_lch"


def is_leached(key):
    return key.endswith(LEACHED_SUFFIX)


def base_element(key):
    """Element of a water/ice composition key ("Na_lch" -> "Na"; others unchanged)"""
    return key[:-len(LEACHED_SUFFIX)] if is_leached(key) else key


def merge_leached(comp):
    """Copy of a composition with each <el>_lch entry added to <el>"""
    out = {}
    for k, v in comp.items():
        e = base_element(k)
        out[e] = out.get(e, 0.0) + v
    return out


def free_water_to_ice(rock, ice, T_K=273.15, P_Pa=5e7):
    """
        Move the rock's free water into the ice: Perple_X equilibrates the rock (without
        rock-bound elements) at T_K, P_Pa, and the H and O of its fluid phase(s) become ice;
        the water its minerals hold stays in the rock. (MEEMUM gives no result below 0 °C;
        the free fluid of the Demo rock changes by <1% between 0 and 25 °C and 0 and
        1.3 kbar.) rock and ice are {element: mass} and are modified in place.
        Returns the mass of water moved and the rock's mineral assemblage (phase names
        and phase data, fluid removed) for Planet.set_initial_minerals: the rock's
        properties then come from its minerals rather than from the "undiff" table entry
        (which stands for rock with all of its water).
    """
    import perplex
    comp = {e: m for e, m in rock.items() if e not in rock_bound_elements and m > 0}
    total = sum(comp.values())
    rows, names, _, err, out_file = perplex.equilibrate(
        {e: 100 * m / total for e, m in comp.items()}, P_Pa / 1e8, T_K - 273.15)
    if not names:
        raise ExternalToolError(f"Perple_X gave no assemblage for the initial rock ({err}); see {out_file}")
    moved = 0.0
    for name, row in zip(names, rows):
        if not str(name).startswith("F"):
            continue
        for el in ("H", "O"):
            m = row["wt%"] / 100 * row.get(el, 0.0) / 100 * total
            m = min(m, rock.get(el, 0.0))
            rock[el] -= m
            ice[el] = ice.get(el, 0.0) + m
            moved += m
    keep = [i for i, n in enumerate(names) if not str(n).startswith("F")]
    return moved, [names[i] for i in keep], [dict(rows[i]) for i in keep]


def add_organics(rock, c_fraction=None, formula=None):
    """
        Move part of a rock composition into organic matter: c_fraction of the rock's C,
        together with H, N, O and S in the proportions of `formula` (atoms per 100 C), is
        taken from the inorganic entries and stored under "<element>_org". The total is
        unchanged.
    """
    c_fraction = organic_c_fraction if c_fraction is None else c_fraction
    formula = organic_formula if formula is None else formula
    molC = rock.get("C", 0.0) * c_fraction / _ORG_MOLAR_MASS["C"]
    for e, atoms in formula.items():
        m = molC * atoms / formula["C"] * _ORG_MOLAR_MASS[e]
        if m > rock.get(e, 0.0):
            raise ValueError(f"not enough {e} in the rock for organic matter "
                             f"({m:.4g} needed, {rock.get(e, 0.0):.4g} available)")
        rock[e] -= m
        rock[e + ORGANIC_SUFFIX] = rock.get(e + ORGANIC_SUFFIX, 0.0) + m

L_ICE = 334e3   # latent heat of melting of water ice (J/kg)

def is_dissolved_only(element):
    """
        True if this element, when dissolved in pore water, stays in the water when Perple_X
        re-equilibrates the rock or a cell copies its rock composition
    """
    if is_leached(element):
        return True
    if eq36_leaching:
        return element not in ("H", "O")
    return element in dissolved_only_elements


# Element mass balance is checked every time step: a warning is recorded if any
# element's total mass drifts from its initial value by more than this fraction.
mass_balance_rtol = 1e-9

# Seconds before an external program is considered hung and stopped
external_timeouts = {"perplex": 600, "eq3": 120, "eq6": 600}

# How many EQ3/6 runs to execute at the same time (1 = one after another).
# Results do not depend on this setting.
parallel_workers = int(_os.environ.get("WOW_WORKERS", max(1, (_os.cpu_count() or 2) - 1)))
######################################################################


# Required packages
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
from molmass import Formula

# import WOW helper files
from decay import *
from thermalConduction import *
from aqStep import *
from matTrans import *
from rockEquil import *
from lookupProps import *
from plotHelper import *
import diagnostics
from diagnostics import WOWError, InvalidStateError, MassBalanceError, ExternalToolError

# System to define cell types
class cellTypes:
    UNDIFF=0  # Use for cells that are primordial frozen accreted material
    MIXED=1   # Use for cells that are at compositional boundaries (e.g., rocky-mantle/ocean interface or ice/ocean interface)
    FLUID=2   # Use for cells that are fluid (e.g., ocean)
    ROCK=3    # Use for cells that are part of the rocky interior (may have fluid in pore space in future implementations).
    ICE=4     # Use for cells that are part of the outer ice shell
    IGNORE=5  # Use for testing or error catching





##############################################
#
#  Grid cell class
#
##############################################

# Class for grid cells
class gridCell:
    def __init__(self):
        """
        A grid cell is one radius increment of the full planet/moon/asteroid model. A full model is composed of many grid cells.
        A grid cell retains the same mass throughout the entire simulation, though its volume may change as its composition and density does.
        The grid cell contains all cell specific properties including composition and physical properties.
        """

        # Basic cell definition and states
        self.Celltype = 0     # See cellType class above
        self.ind = 0          # what position the cell is in in the grid
        self.Time=0           # The current time step in the model (is this redundant? Not every cell needs its own time counter)
        self.Top=0            # The top bound of the cell, in meters, measured from the core.
        self.Bot=0            # The bottom bound of the cell, in meters, measured from the core.
        self.Vol=0            # The volume of the cell
        self.Mass=0           # The mass of the cell (This is defined to stay constant once initialized)
        self.Temp=0           # The current temperature of the cell
        self.MaxOrgTemp=0     # The maximum temperature thet the organics have reached in the cell NEEDS TO BE UPGRADED! BAD IDEA
        self.Press=0          # The current pressure within the cell
        # Cell properties
        self.Dens=0           # The current density of the cell
        self.DenCo=[0,0,0]    # ADD NOTE
        self.TCond=0          # The thermal conductivity of the cell
        self.TCondCo=[0,0,0]  # ADD NOTE
        self.Cp=0             # The heat capacity of the cell
        self.CpCo=[0,0,0]     # ADD NOTE
        self.Porosity=0       # The porosity of the cell (NOT IMPLEMENTED YET)

        # Cell aqueous composition
        self.pH=0             # pH of the fluid component  
        self.pH2=0            # pH2 of the fluid component  
        self.fO2=0            # fO2 (e.g., redox state) of the fluid component  
        self.AqComp = dict()  # A dictionary to store the elemental composition of the aqueous component
        self.AqSpec = dict()  # A dictionary to store the aqueous speciation of the aqueous composition
        self.AqAct = dict()  # A dictionary to store the aqueous speciation of the aqueous composition
        self.AqMin = dict()   # A dictionary to store the precipitated minerals of the aqueous composition
        self.AqGas = dict()   # A dictionary to store the aqueous gasses of the aqueous composition
        self.AqMass=0         # A helper variable to store just the mass of the aqueous component
        
        # Cell radiosotopes
        self.RIComp = dict()  # A dictionary to store radioisotope abundances

        # Cell ice composition
        self.IceComp= dict()  # A dictionary to store the composition of the ice component
        self.IceMass=0        # A helper variable to store the mass of the ice component
        
        # Cell rock compositions
        self.RockComp=dict()  # A dictionary to store elemental abundances of the rock composition
        self.RockPhases=[]    # An array to store the list of mineral phases
        self.RockPhaseDat=[]  # An array to store dictionaries of properties for each mineral phase
        self.RockMass=0       # A helper variable to store the mass of just the rock component 
        #self.OrigOrgMass=0    # what wt% of the cell was originally IOM
        self.OrgComp=dict()   # A dictionary to store elemental abundances of the organics in the rock composition
        
        # Flags and condition variables
        self.TempStep=50      # How many degrees to change before mineralogy will be equilibrated
        self.lastEquil=0      # Last quilibration temperature
        self.lastEnthalpy=0   # Last enthalpy of formation for the mineral phase assemblage (J/kg)
        self.latentHeat=0     # A buffer to store latent heat that must be resolved (J)
        self.latentFreeze=0   # A buffer to store latent heat from freezing (J)
        self.melt_point=273.15  # where its ice melts (K): the ocean's freezing point if it touches an ocean (Planet.ocean_heat)
        self.HtoAdd=0         # Extra heat to add (K)
        self.perplex_ran=False    # Perple_X gave a reaction heat this step (copied cells use it)
        self.rxn_heat_per_kg=0.0  # that reaction heat (J per kg of the equilibrated system)
        self.energy_terms=_collections.Counter()  # this step's energy changes by process (J; see Planet.energy_log)
        self.doUpdate=0       # Flag to decide whether or not to reequilibrate aqueous component

        self.onlyonce = True
        self.aq_last = None   # (T, P, water fractions, rock fractions) at the last EQ3/6 calculation
        # Currently, when thermodynamic equilibrium predicts a change in composition, it saves the ammount of heat required, or produced,
        # into the latent heat variable. Temperature of the cell cannot be increased until a latent heat deficit is accounted for. 
        # This method is backwards. The latent heat should be addressed in concurance with equilibrium, not afterwards. But that's tough to do.
        
    def cell_decay(self,dtime):
        """
           Updates the abundances of radioactive isotopes after decaying for a set interval of time, dtime.
        """
        for i in self.RIComp:
            self.RIComp[i]=Decay.calcDecayFrac(i,self.RIComp[i],dtime)
        
    def energy(self):
        """
           The cell's energy for the energy budget (J): sensible heat M*Cp*T, minus heat still
           owed to pending reactions or melting (latentHeat), plus heat still to be released
           by freezing (latentFreeze) or added from exothermic reactions (HtoAdd)
        """
        return self.Mass*self.Cp*self.Temp - self.latentHeat + self.latentFreeze + self.HtoAdd

    def cell_heat(self,dtime):
        """
           Calculates the heat produced from decaying radioactive isotopes over the time interval, dtime. Updates the temperature of the cell.
        """
        DT = 0   # change in temperature
        for i in self.RIComp:
            DT = DT + Decay.calcHeatProd(i, self.RIComp[i], self.Cp, dtime)
        self.energy_terms["radiogenic"] += DT*self.Mass*self.Cp

        # applies heat to the latent heat deficit buffer first, then changes the cell temperature if not zero.
        if self.latentHeat>0:
            self.latentHeat=self.latentHeat-(DT*self.Mass*self.Cp)
            if self.latentHeat<0:
                self.Temp = self.Temp-(self.latentHeat/self.Cp/self.Mass)
                self.latentHeat=0
        else:
            self.Temp+=DT
        
    def apply_aq_result(self, kind, result):
        """
           Store the result of an EQ3/6 calculation (from callAqEquil for kind="fluid",
           callAqRockEquil for kind="rock") on the cell.
        """
        dissolved = None
        if kind == "fluid":
            newpH, newpH2, newMin, newAq, newAct, newGas, addH = result
        else:
            newAq, newAct, newpH, newpH2, newGas, newMin, dissolved = result
        if not newAq:
            # no result (EQ3NR or EQ6 failed, or no water): clear the old one and calculate
            # again at the next step, rather than counting this as a completed calculation
            self.clear_aq_result()
            return
        self.AqSpec = newAq
        self.AqAct = newAct
        self.pH = newpH
        self.pH2 = newpH2
        self.AqGas = newGas
        self.AqMin = newMin
        # Trigger reference: T, P and water as they went into EQ3/6, rock as it came out.
        # (Water after leaching would differ from the well-mixed water the cell gets back
        # after the next transport step, and retrigger the cell every step.)
        before = self.aq_state()
        if dissolved is not None and eq36_leaching:
            self.leach(dissolved)
        after = self.aq_state()
        self.aq_last = (before[0], before[1], before[2], after[3])

    def leach(self, dissolved):
        """
           Set the pore water's dissolved load to the water-rock equilibrium from EQ3/6,
           keeping a ledger of what the water has leached from the rock. For each element
           (except H, O and rock-bound ones) the water holds a native part D (released by
           Perple_X, melted ice, ...; key "<el>") and a leached part L (key "<el>_lch").
           EQ3/6 equilibrated D in full with a W:R share of the rock-derived inventory R + L,
           giving the dissolved amount X (kg, for this cell's water):
             X >= D: native stays dissolved, L' = X - D (at most R + L)
             X <  D: native is supersaturated; L' = 0 and D - X precipitates into the rock
           Only rock-derived material is ever leached, repeating the calculation with
           nothing changed gives the same result, and every element is conserved exactly.
               dissolved - {element: kg dissolved at equilibrium} for this cell's water
        """
        elements = ({base_element(k) for k in self.AqComp} | set(self.RockComp) | set(dissolved)) \
            - {"H", "O"} - rock_bound_elements
        for e in sorted(elements):
            if is_organic(e):
                continue
            lk = e + LEACHED_SUFFIX
            D = self.AqComp.get(e, 0.0)
            L = self.AqComp.get(lk, 0.0)
            R = self.RockComp.get(e, 0.0)
            X = dissolved.get(e, 0.0)
            if X >= D:
                D_new, L_new = D, min(X - D, R + L)
            else:
                D_new, L_new = X, 0.0
            R_new = R + L + D - L_new - D_new
            if D_new != D:
                self.AqComp[e] = D_new
            if L_new != L:
                self.AqComp[lk] = L_new
            if R_new != R:
                self.RockComp[e] = R_new

    def reactive_rock(self):
        """
           The rock composition (kg) that EQ3/6 may react with the pore water: the cell's rock
           without rock-bound elements and without the phases in eq36_inert_phases
        """
        rock = {e: v for e, v in self.RockComp.items() if e not in rock_bound_elements}
        names = list(self.RockPhases)
        def base(n):
            return (n[:-3] if n.endswith("_rs") else n).split("_")[0]
        solids = [(n, d) for n, d in zip(names, self.RockPhaseDat)
                  if n != "Bulk_rs" and base(n) != "F" and isinstance(d, dict)]
        total = sum(d.get("wt%", 0.0) for _, d in solids)
        if total <= 0:
            return rock
        rock_mass = sum(rock.values())
        for n, d in solids:
            if base(n) in eq36_inert_phases:
                phase_mass = d["wt%"] / total * rock_mass
                for e in rock:
                    x = d.get(e, 0.0)
                    if x == x and x > 0:
                        rock[e] = max(0.0, rock[e] - phase_mass * x / 100)
        return rock

    def aq_state(self):
        """
           Temperature, pressure and water/rock compositions (mass fractions) used to decide
           when EQ3/6 needs to run again
        """
        def fractions(comp):
            tot = sum(comp.values())
            return {e: v / tot for e, v in comp.items()} if tot > 0 else {}
        water = {e: v for e, v in self.AqComp.items() if not is_leached(e)}
        return (self.Temp, self.Press, fractions(water), fractions(self.RockComp))

    def aq_run_temperature(self, kind):
        """
           Temperature (K) at which to run EQ3/6 for this cell's water, or None if it gets
           no aqueous chemistry at its temperature (eq36_run_temperature). Counts clamped and
           skipped cell-steps in eq36_skip_counts; a skipped cell's previous results are
           cleared and it is calculated again as soon as it is back in range.
               kind - "fluid" or "rock" (for the counts)
        """
        T_run, status = eq36_run_temperature(self.Temp, self.Press)
        if status != "ok":
            eq36_skip_counts[status + ":" + kind] += 1
        if T_run is None:
            self.clear_aq_result()
        return T_run

    def clear_aq_result(self):
        """
           Remove the cell's aqueous results (no valid EQ3/6 result at its current state);
           its next EQ3/6 calculation then runs as soon as it is possible.
        """
        self.AqSpec = {}
        self.AqAct = {}
        self.pH = np.nan
        self.pH2 = np.nan
        self.AqGas = {}
        self.AqMin = {}
        self.aq_last = None

    def aq_update_needed(self):
        """
           True if the cell has changed significantly (eq36_trigger) since its last EQ3/6
           calculation, or has never had one
        """
        if self.aq_last is None:
            eq36_trigger_counts["first"] += 1
            return True
        T0, P0, w0, r0 = self.aq_last
        T1, P1, w1, r1 = self.aq_state()
        if abs(T1 - T0) >= eq36_trigger["T"]:
            eq36_trigger_counts["T"] += 1
            return True
        if abs(P1 - P0) > eq36_trigger["P"] * max(abs(P0), 1e5):
            eq36_trigger_counts["P"] += 1
            return True
        for label, a, b in (("water", w0, w1), ("rock", r0, r1)):
            for e in sorted(set(a) | set(b)):
                x, y = a.get(e, 0.0), b.get(e, 0.0)
                big = max(x, y)
                if big >= eq36_trigger["min_fraction"] and abs(x - y) / big > eq36_trigger["composition"]:
                    eq36_trigger_counts[label + ":" + e] += 1
                    return True
        return False

    def cell_equilibrate(self,k,perplex,eq36,name,M_Cl,aq_jobs=None):
        """
           Equilibrates the composition of the cell depending on its temperature and pressure.
           k: the current time step. Used for debugging I think? Not needed anymore.
           perplex: A boolean flag to decide whether to reequilibrate the mineral assemblage with perplex on this iteration or not.
           eq36: A boolean flag to decide whether to reequilibrate the fluid with eq36 on this iteration.

           aq_jobs: if a list is given, EQ3/6 calculations are not run here but appended to it
                    as (cell, kind, function, args), to be run later (in parallel) by the Planet.
                    Their results are only stored on the cell, never read during the time step,
                    so deferring them does not change the results.

           returns doUpate: a flag to decide whether eq36 needs to be run on the next iteration or not (decided by whether perplex ran)
        """
        self.perplex_ran = False  # set when this cell's Perple_X step gives a reaction heat
        # Gets cell type
        ct = self.Celltype
        
        # Updates rock, ice, and fluid masses before equilibration steps
        self.RockMass=self.getRockMass()  
        self.IceMass=self.getIceMass()    
        self.AqMass=self.getWaterMass()   

        iceImp={}
        # If statements to decide which type of equilibration is needed based on what type of composition the cell has.

        # Fluid cell uses eq36 equilibration (NOT COMPLETE)
        if ct==cellTypes.FLUID:
            # Ocean water freezes and melts in Planet.ocean_heat (in transferHeat), only in
            # the top ocean cell (the ice-water interface)
            AqCompH2O = aqStep.refactor_water(self.AqComp) if self.AqComp else {}
            heat=0
            heat2=0
            T_run = self.aq_run_temperature("fluid") if "H" in self.AqComp else None
            if T_run is not None and self.aq_update_needed():
                args = (dict(AqCompH2O), self.Press, T_run, name, self.ind, M_Cl)
                if aq_jobs is None:
                    self.apply_aq_result("fluid", aqStep.callAqEquil(*args))
                else:
                    aq_jobs.append((self, "fluid", aqStep.callAqEquil, args))
                heat+=0 #addH
                self.doUpdate=0
 
        # Ice shell uses FREZCHEM equilibration (NOT YET IMPLEMENTED!!!!!!)
        if ct==cellTypes.ICE:
            # Ice above its melting point (273.15 K, or the ocean's freezing point if it
            # touches an ocean) melts partially: just enough of it to cool the cell back to
            # it. The cell then holds ice and water (an ice-water interface cell, FLUID).
            # (Before, all of its ice melted at once and the melting heat was owed as
            # latentHeat.)
            C = self.Mass*self.Cp
            if self.Temp > self.melt_point and C > 0:
                m = self.melt_ice(min(self.getIceMass(), (self.Temp-self.melt_point)*C/L_ICE))
                self.Temp -= m*L_ICE/C
                self.energy_terms["latent_melt"] -= m*L_ICE
                if m > 0:
                    self.lastEquil=0

        # Rock cell uses perplex equilibration (a MIXED seafloor cell too: its rock and all of
        # its water, pore water and the bottom of the ocean, are treated as for a rock cell)
        if ct in (cellTypes.ROCK, cellTypes.MIXED):
            if "H" in self.AqComp:
                WR=water_rock_ratio
                AqCompH2O = aqStep.refactor_water(self.AqComp)
                # pore water (and a MIXED cell's ocean part) freezes and melts partially, in
                # Planet.transferHeat (mixed_phase_change). (Before, a ROCK cell's pore water
                # froze all at once (simple_freeze), with its heat in latentFreeze, and the
                # cell, now rock and ice, was taken for undifferentiated crust.)
                heat2, frozen, newIceComp = 0, False, None
                if frozen:
                    # All pore fluid freezes; solutes stay trapped in the ice.
                    # (Previously a typo, self.Aqcomp, left the fluid in AqComp and
                    # IceComp became the same dict, so the water was counted twice.)
                    for el, m in self.AqComp.items():
                        self.IceComp[el] = self.IceComp.get(el, 0) + m
                    self.AqComp = {}
                    self.energy_terms["latent_freeze"] += heat2
                    self.latentFreeze += heat2
                T_run = self.aq_run_temperature("rock") if not frozen else None
                if T_run is not None and self.aq_update_needed():
                    args = (self.reactive_rock(), dict(self.AqComp), self.Press, T_run, WR, name, self.ind, M_Cl)
                    if aq_jobs is None:
                        self.apply_aq_result("rock", aqStep.callAqRockEquil(*args))
                    else:
                        aq_jobs.append((self, "rock", aqStep.callAqRockEquil, args))
            if perplex and self.Temp-self.lastEquil>self.TempStep and self.onlyonce:
                self.onlyonce=True
                T_prev = self.lastEquil if self.lastEquil > 0 else None
                tempRC,tempRPD,tempRP,E,NOT,vols,success,rxn,sysMass=rockEquil(self.RockComp, self.AqComp, self.Press, self.Temp, self.MaxOrgTemp, T_prev)
                if success:
                    # Perple_X equilibrated the rock plus the pore water (except elements
                    # that stay dissolved); tempRC holds mass fractions of that total.
                    kept = {e: m for e, m in self.AqComp.items() if is_dissolved_only(e)}
                    merged = self.getRockMass() + self.getWaterMass() - sum(kept.values())
                    self.MaxOrgTemp=NOT
                    self.RockComp=tempRC
                    self.AqComp = kept
                    self.RockPhaseDat=tempRPD
                    self.RockPhases=tempRP
                    self.OrgComp=vols
                    for key in self.RockComp:
                        self.RockComp[key] *= merged
                    # Reaction heat since the previous equilibration (rockEquil): endothermic
                    # heat goes into the latent-heat buffer, to be paid before the temperature
                    # rises; exothermic heat is added to the cell (HtoAdd). (Before, the
                    # change of Perple_X's solid enthalpy times the cell's mass was used, which
                    # also counted the sensible heat of the warming and left out the fluid.)
                    if rxn is not None:
                        q = rxn*sysMass
                        self.energy_terms["latent_reaction"] -= q
                        self.latentHeat += q
                        if self.latentHeat<0:
                            self.HtoAdd += -self.latentHeat
                            self.latentHeat=0
                        self.rxn_heat_per_kg = rxn
                        self.perplex_ran = True
                    self.lastEnthalpy=E
                    self.lastEquil=self.Temp
                    self.doUpdate=1
                else:
                    self.lastEquil=self.Temp # DEBUGGING HACK. GET RID OF
            if self.Temp-self.lastEquil<-50: #get rid of hard coded number
                self.doUpdate = 1
                self.lastEquil = self.Temp
                #print("perplexed")
        
        # Undifferentiated cell does not use thermodynamics to equilibrate. Melts at 273K. This should be improved.
        if ct==cellTypes.UNDIFF:
            heat=0
            # (melts at 273.15 K, or at the ocean's freezing point if it touches an ocean)
            heat=callIceEquil(self.IceComp, self.AqComp, self.Press, self.Temp, self.melt_point)
            if heat>0:
                self.Celltype=cellTypes.ROCK
                self.energy_terms["latent_melt"] -= heat
                self.latentHeat+=heat
                # the heat above the melting point goes into the melting
                C = self.Mass*self.Cp
                self.Temp = self.melt_point + self.pay_latent((self.Temp-self.melt_point)*C)/C
                self.lastEquil=0

        #if self.Celltype==cellTypes.IGNORE:
        #    self.AqComp={"H2O":1}

        # Return necessary flags for future equilibration steps
        return self.doUpdate, iceImp
 
    def cell_updateProp(self, ks, rhos, cps, crossRef):
        """
           Updates the physical and thermal properties of the cell, to be done after an equilibration step.
        """
        if True: #self.doUpdate:
            self.TCond=LookupProps.calcThermalCond(ks,crossRef,self.Press,self.Temp,self.RockPhases,self.RockPhaseDat,self.IceComp,self.AqComp,self.Mass,self.RockComp)
            self.Cp= LookupProps.calcHeatCap(cps,crossRef,self.Press,self.Temp,self.RockPhases,self.RockPhaseDat,self.IceComp,self.AqComp,self.Mass,self.RockComp)
            self.Dens=LookupProps.calcDens(rhos,crossRef,self.Press,self.Temp,self.RockPhases,self.RockPhaseDat,self.IceComp,self.AqComp,self.Mass,self.RockComp)
            if self.Celltype==cellTypes.MIXED and self.ocean_water_mass() > 0:
                self.TCond = self.mixed_conductivity(ks, rhos, crossRef)


            if self.TCond != self.TCond:
                self.TCond=3.6
                diagnostics.warn("nan_property", "thermal conductivity was NaN; reset to 3.6", cell=self.ind)
            if self.Cp != self.Cp:
                self.Cp=1500
                diagnostics.warn("nan_property", "heat capacity was NaN; reset to 1500", cell=self.ind)
            if self.Dens != self.Dens:
                self.Dens=1500
                diagnostics.warn("nan_property", "density was NaN; reset to 1500", cell=self.ind)

            if self.Cp>5000:
                # more than liquid water: points to a composition or property-table problem
                diagnostics.warn("extreme_cp", f"heat capacity {self.Cp:.0f} J/kg/K > 5000", cell=self.ind)

            #self.Vol=self.Mass/self.Dens
        if self.HtoAdd>0:
            self.Temp+=self.HtoAdd/self.Cp/self.Mass
            self.HtoAdd=0
        return

    def pay_latent(self, Q):
        """Use heat Q (J, >= 0) to pay the cell's latentHeat; returns what is left"""
        paid = min(Q, max(self.latentHeat, 0.0))
        self.latentHeat -= paid
        return Q - paid

    def h2o_mass(self):
        """Mass of the H and O of the cell's water (kg), the part that can freeze"""
        return self.AqComp.get("H", 0.0) + self.AqComp.get("O", 0.0)

    def freeze_water(self, m):
        """
           Freeze m kg of the cell's water: its H and O, in proportion (solutes stay in the
           liquid). Returns the mass frozen (at most the H and O of the water).
        """
        h2o = self.h2o_mass()
        m = min(max(m, 0.0), h2o)
        if m <= 0:
            return 0.0
        f = m / h2o
        for el in ("H", "O"):
            dm = self.AqComp.get(el, 0.0) if f >= 1.0 else self.AqComp.get(el, 0.0) * f
            self.AqComp[el] = self.AqComp.get(el, 0.0) - dm
            self.IceComp[el] = self.IceComp.get(el, 0.0) + dm
        return m

    def melt_ice(self, m):
        """
           Melt m kg of the cell's ice (all of its elements in proportion, so solutes trapped
           in it are released). Returns the mass melted.
        """
        ice = self.getIceMass()
        m = min(max(m, 0.0), ice)
        if m <= 0:
            return 0.0
        f = m / ice
        for el in list(self.IceComp):
            dm = self.IceComp[el] if f >= 1.0 else self.IceComp[el] * f
            self.IceComp[el] -= dm
            self.AqComp[el] = self.AqComp.get(el, 0.0) + dm
        if f >= 1.0:
            self.IceComp = {}
        return m

    def mixed_phase_change(self):
        """
           Partial freezing and melting of a MIXED (seafloor) cell, as freeze_complex does
           for ocean cells. Below the freezing point of its water it freezes just enough
           water (pure H2O; solutes stay in the liquid) to warm back to the freezing point;
           above it, it melts just enough of its ice to cool back to it. The latent heat is
           the cell's own (334 kJ/kg). If all of its water freezes, its solutes are trapped
           in the ice; melting ice releases them in proportion.
           Returns the mass of water frozen (positive) or melted (negative), kg.
        """
        L = 334e3
        C = self.Cp * self.Mass
        if C <= 0:
            return 0.0
        h2o = self.AqComp.get("H", 0.0) + self.AqComp.get("O", 0.0)
        fp = calcFreezePoint(aqStep.refactor_water(dict(self.AqComp))) if h2o > 0 else 273.15
        if self.Temp < fp and h2o > 0:
            m = min(h2o, (fp - self.Temp) * C / L)
            f = m / h2o
            for el in ("H", "O"):
                dm = self.AqComp[el] * f
                self.AqComp[el] -= dm
                self.IceComp[el] = self.IceComp.get(el, 0.0) + dm
            if f >= 1.0:   # all frozen: the solutes stay in the ice
                for el in [e for e in self.AqComp if e not in ("H", "O")]:
                    self.IceComp[el] = self.IceComp.get(el, 0.0) + self.AqComp.pop(el)
                self.AqComp = {e: v for e, v in self.AqComp.items() if v != 0}
            self.Temp += m * L / C
            self.energy_terms["latent_freeze"] += m * L
            return m
        ice = self.IceComp.get("H", 0.0) + self.IceComp.get("O", 0.0)
        if self.Temp > fp and ice > 0:
            m = min(ice, (self.Temp - fp) * C / L)
            f = m / ice
            for el in list(self.IceComp):
                dm = self.IceComp[el] * f
                self.IceComp[el] -= dm
                self.AqComp[el] = self.AqComp.get(el, 0.0) + dm
            if f >= 1.0:
                self.IceComp = {}
            self.Temp -= m * L / C
            self.energy_terms["latent_melt"] -= m * L
            return -m
        return 0.0

    def mixed_conductivity(self, ks, rhos, crossRef):
        """
           Effective conductivity of a MIXED cell: its ocean part convects (no resistance),
           so heat crosses only the rock part (rock plus pore water), whose conductivity is
           scaled by the inverse of its volume fraction of the cell.
        """
        W = self.getWaterMass()
        if W <= 0:
            return self.TCond
        f = min(self.pore_capacity() / W, 1.0)          # share of the water in the pores
        pore = {e: m * f for e, m in self.AqComp.items()}
        M_rp = self.getRockMass() + sum(pore.values())
        if M_rp <= 0:
            return self.TCond
        k_rp = LookupProps.calcThermalCond(ks, crossRef, self.Press, self.Temp, self.RockPhases,
                                           self.RockPhaseDat, {}, pore, M_rp, self.RockComp)
        rho_rp = LookupProps.calcDens(rhos, crossRef, self.Press, self.Temp, self.RockPhases,
                                      self.RockPhaseDat, {}, pore, M_rp, self.RockComp)
        x = (M_rp / rho_rp) / (self.Mass / self.Dens)    # volume fraction of the rock part
        return k_rp / min(max(x, 1e-3), 1.0)

    def calc_porosity(self,rhos,crossRef):
        """
            Calculates porosity based on non-rock mass
        """
        if self.Celltype in (cellTypes.ROCK, cellTypes.MIXED):
            rockDens = LookupProps.getRockDens(rhos, crossRef, self.Press, self.Temp, self.RockPhases, self.RockPhaseDat, self.Mass, self.RockComp)
            totalDens = LookupProps.calcDens(rhos, crossRef, self.Press, self.Temp, self.RockPhases, self.RockPhaseDat, self.IceComp, self.AqComp, self.Mass, self.RockComp)
            vol = self.Mass / totalDens
            porosity=1-(self.getRockMass()/rockDens)/vol
            return porosity
        else:
            return 0

    def collapse_porosity(self,force_por):
        """
            Calculates expected porosity based on pore closure pressure and updates cell's porosity.
        """
        if self.Celltype in (cellTypes.ROCK, cellTypes.MIXED):
            nP = np.exp(-self.Press / 6e7) * 0.4
            if self.Porosity>nP:
                self.Porosity = nP
            if nP<0.05:
                self.Porosity=0.0
            if force_por>=-0.01: # Fix to make better check condition
                self.Porosity = force_por


    def copy_cell(self,OldCell,time):
        """
           Used to copy the composition and properties of one cell to a new cell.
           Inputs:
              time: the current time step
              OldCell: the previous cell to be copied
        """
        self.Time=time
        self.energy_terms=_collections.Counter()
        self.ind=OldCell.ind
        self.Temp=OldCell.Temp
        self.MaxOrgTemp=OldCell.MaxOrgTemp
        self.Press=OldCell.Press
        self.Celltype = OldCell.Celltype
        self.AqComp = OldCell.AqComp.copy()
        self.AqSpec = OldCell.AqSpec.copy()
        self.AqAct = OldCell.AqAct.copy()
        self.AqMin = OldCell.AqMin.copy()
        self.AqGas = OldCell.AqGas.copy()
        self.pH=OldCell.pH
        self.pH2=OldCell.pH2
        self.fO2=OldCell.fO2
        self.RIComp = OldCell.RIComp.copy()
        self.IceComp= OldCell.IceComp.copy()
        self.RockComp=OldCell.RockComp.copy()
        #self.OrgComp=OldCell.OrgComp.copy()
        #self.OrigOrgMass=OldCell.OrigOrgMass
        self.RockPhases=OldCell.RockPhases.copy()
        self.RockPhaseDat=OldCell.RockPhaseDat.copy()
        self.Top=OldCell.Top
        self.Bot=OldCell.Bot
        self.Vol=OldCell.Vol
        self.Mass=OldCell.Mass
        self.AqMass=OldCell.AqMass
        self.IceMass=OldCell.IceMass
        self.RockMass=OldCell.RockMass
        self.Dens=OldCell.Dens
        self.DenCo=OldCell.DenCo
        self.TCond=OldCell.TCond
        self.TCondCo=OldCell.TCondCo
        self.Cp=OldCell.Cp
        self.CpCo=OldCell.CpCo
        self.Porosity=OldCell.Porosity
        self.TempStep=OldCell.TempStep
        self.lastEquil=OldCell.lastEquil
        self.latentHeat=OldCell.latentHeat
        self.melt_point=OldCell.melt_point
        self.latentFreeze = OldCell.latentFreeze
        self.lastEnthalpy = OldCell.lastEnthalpy
        self.onlyonce = OldCell.onlyonce
        self.aq_last = OldCell.aq_last
        
    def calc_vol(self):
        """
           Calculates the volume of the cell from the upper and lower radii of the cell.
        """
        V1=4/3*np.pi*self.Top**3
        V2=4/3*np.pi*self.Bot**3
        self.Vol=V1-V2
    
    def calc_thickness(self,Bot):
        """
           Calculates the thickness of the cell from the mass, density, and radial extent of the bottom of the cell.
           Designed to be done in a loop over all grid cells, solving from the core to surface, passing the top radius of one cell
           to be the bottom radius of the next cell.

           Input: Bot, the bottom of the cell, measured as distance from the core in meters.
           Output: Top, the top of the cell in meters.
        """
        self.Bot=Bot 
        V2=4/3*np.pi*self.Bot**3
        self.Vol=self.Mass/self.Dens
        V1=self.Vol+V2
        T3 = V1/(4/3*np.pi)
        self.Top=T3**(1/3)
        return self.Top

    # Is this funciton still necessary?
    def calc_den_Mass(self):
        """
           Calculates the mass of the cell from the cells volume and density.
        """
        self.Mass=self.Vol*self.Dens

    # Is this function necesssary or a good idea? The mass of each cell should never change.
    def calc_Mass(self):
        """
           Calculates the mass of the cell from the sum of the masses of the rock, ice, and fluid components
        """
        self.Mass=self.getRockMass()+self.getIceMass()+self.getWaterMass()

    def getRockMass(self):
        """
           Adds up the masses of all the mineral components
        """
        sumR=0
        for i in self.RockComp:
            sumR=sumR+self.RockComp[i]
        return sumR

    def getAqMass(self):
        """
           Adds up the masses of all the aqueous components
        """
        sumR=0
        for i in self.AqComp:
            sumR=sumR+self.AqComp[i]
        return sumR
    
    def getIceMass(self):
        """
           Adds up the masses of all the ice components
        """
        sumI=0
        for i in self.IceComp:
            sumI=sumI+self.IceComp[i]
        return sumI

    def getWaterMass(self):
        """
           Adds up the masses of all the water components
        """
        sumW=0
        for i in self.AqComp:
            sumW=sumW+self.AqComp[i]
        return sumW

    def removeWaterMass(self):
        """
           Sets aqueous composition to empty, and returns existing composition
        """
        WaterDict=self.AqComp.copy()
        self.AqComp={}
        return WaterDict
    
    def removeRockMass(self):
        """
           Sets rock composition to empty, and returns existing composition
        """
        rockDict=self.RockComp.copy()
        self.RockComp={}
        return rockDict

    # Is this still necessary
    def replaceMass(self,wcomp,rcomp):
        """
           update the rock and water dictionaries with new compositions
        """
        self.RockComp=rcomp
        self.AqComp=wcomp
        self.reclassify()
     
    def pore_capacity(self):
        """
           Mass of water the rock's pores hold (kg), with porosity as a mass fraction of
           rock plus pore water, as matTrans.squishRocks fills rock cells
        """
        phi = min(max(self.Porosity, 0.0), 0.99)
        return self.getRockMass() * phi / (1.0 - phi)

    def ocean_water_mass(self):
        """
           Water in the cell beyond what its pores hold (kg): in a MIXED cell, the bottom of
           the ocean
        """
        return max(self.getWaterMass() - self.pore_capacity(), 0.0)

    # This funciton should be improved. If its even necessary?
    def reclassify(self):
        """
           Checks the cell's composition and updates the cell type accordingly.
        """
        if self.getRockMass()==0 and not self.getWaterMass()==0: #not self.RockComp:
            self.Celltype=cellTypes.FLUID
        elif self.getRockMass()==0 and self.getWaterMass()==0: #not self.AqComp:
            self.Celltype=cellTypes.ICE
        elif self.getIceMass()==0 and not self.getRockMass()==0: #self.getWaterMass()==0: #not self.AqComp:
            if self.ocean_water_mass() > mixed_cell_min_ocean_fraction * self.Mass:
                self.Celltype=cellTypes.MIXED
            else:
                self.Celltype=cellTypes.ROCK
        #elif np.abs(self.getRockMass()-self.Mass*(1-self.Porosity))<1000:
        #    self.Celltype = cellTypes.ROCK
        #elif not self.getRockMass()==0 and not self.getWaterMass()==0:
        #    self.Celltype=cellTypes.MIXED
        elif not self.getRockMass()==0 and not self.getIceMass()==0:
            # rock and ice: primordial material, or a MIXED seafloor cell whose ocean part
            # or a ROCK cell whose pore water has (partly) frozen (they keep freezing and
            # melting partially)
            if self.Celltype in (cellTypes.MIXED, cellTypes.ROCK):
                pass
            else:
                self.Celltype=cellTypes.UNDIFF
        else: #if not self.Celltype==cellTypes.ICE:
            self.Celltype=cellTypes.IGNORE
            

############################################################
#
#   Planet Class
#
############################################################

class Planet:    
    def __init__(self,nr,startTime,endTime,Radius,maxnt,Tstep,Pstep):
        self.name = ""          # what the model name is
        self.nr = nr            # number of grid cells in the model
        self.nt = maxnt         # Maximum number of time steps to take
        self.times=np.array([startTime]) # Array to keep track of time steps
        self.endTime=endTime    # endTime, if maxnt is not reached
        self.boundTemp=0        # surface temperature
        self.radii=np.linspace(0,Radius,nr+1) # Start each cell with the same thickness
        # History of grid cells, [time step, radius]. Rows are created as the model reaches
        # them (allocating all nt*nr cells up front took ~4.6 GB for nr=101, maxnt=20000).
        self.grid = np.empty((self.nt, self.nr), dtype=object)
        for i in range(self.nr):
            self.grid[0, i] = gridCell()
        self.Radius = Radius    # Radius of planet
        self.PressStep=Pstep    # Spacing to determine which cells equilibrate. Equilibrate every Pstep cells, and interpolate between for speed
        self.Mass=0             # Total mass of planet. Should stay the same
        self.TempStep=Tstep     # How many degrees K does a cell have to change before instructing the cell to reequilibrate.
        self.eq36=0             # Flag to decide whether or not to do an ocean equilibration step.
        self.extracts=[{}]*maxnt# Array of dictionaries to store extracted fluid at each time step
        self.energy_step=_collections.Counter()  # energy budget terms of the current step (J)
        self.energy_log=[]                       # energy budget of every step (see timeStep)
        self.hydro_layers=[]                     # this step's hydrothermal layers (bottom, top, Ra, Nu)
        self.kTable= LookupProps.loadk()
        self.rhoTable=LookupProps.loadrho()
        self.cpTable=LookupProps.loadcp()
        self.perpTable=LookupProps.loadperp()
        self.mass_balance_check=dict()
        self.tied_isotopes={}   # {isotope: (parent element, isotope/parent mass ratio at CAI formation)}

    def timeStep(self,k):
        """
           Backbone of modeling software. Calls functions to calculate thermal and chemical evolution of each cell.
        """
        diagnostics.context["step"] = k
        Neq36=0          # Flag to determine whether or not to call EQ36 for aqueous equilibration on this time step
        Yeq36=self.eq36  # Flag to determine whether or not to call EQ36 for aqueous equilibration on this time step 
        self.eq36=0      # Reset internal EQ36 flag
        
        # Energy budget of this step (J; the fixed-temperature surface cell is excluded).
        # Physical terms: radiogenic heat, reaction and phase-change heat (latent_*), and
        # heat to the surface; residual_* terms are energy the model's own operations gain
        # (+) or lose (-): latent-heat buffers overwritten, material moved without its
        # heat or with a changed Cp, the conduction scheme, and the ocean cap.
        self.energy_step = _collections.Counter()
        E0 = self.total_energy(k)

        if k%1000==0:     # Print a statement every 10 time steps so the user can be sure the program is running.
            print("Step "+str(k)+" out of "+str(self.nt))
        #self.check_mass_balance(k,"function start")

        # Chlorine is tracked as an element; EQ3/6 takes each cell's Cl- from its own water
        M_Cl = None

        iceImp={} # what is this for?
        aq_jobs=[] # EQ3/6 calculations queued during the cell loop, run in parallel after it
        #### CALCULATE DECAY HEAT AND EQUILIBRATE CELLS
        # Cells on the Perple_X grid (every PressStep-th cell) depend only on their own
        # state, so they are processed first and in parallel (phase 1). Cells between
        # them copy the rock composition of the grid cell below, so they are processed
        # afterwards, in order (phase 2). Impurities and EQ3/6 jobs are combined in
        # cell order, as before, so results do not depend on the number of workers.
        nr = self.nr
        cell_jobs = [[] for _ in range(nr)]
        outcome = [None] * nr  # (Neq36, iceImpT) for each cell
        copied = {}  # off-grid cell index -> the Perple_X grid cell it copied its minerals from

        def heat_decay(i):
            # isotopes follow their parent elements: set them at the start of the interval
            if self.tied_isotopes:
                self.set_tied_isotopes(self.grid[k,i], 0.0 if k == 0 else self.times[k-1])
            # for first time step only. Calculate how much decay occurs before model starts.
            if k==0:
                self.grid[k,i].cell_decay(self.times[k])
            # for all time steps past the first step, calculate decay and decay heat for each time step.
            if k>0:
                # do not add heat to cell on surface
                if i<self.nr-1:
                    self.grid[k,i].cell_heat(self.times[k]-self.times[k-1])
                self.grid[k,i].cell_decay(self.times[k]-self.times[k-1])

        def process_grid_cell(i):
            heat_decay(i)
            out = self.grid[k,i].cell_equilibrate(k,1,Yeq36,self.name,M_Cl,cell_jobs[i])
            self.grid[k, i].reclassify()
            return out

        # Phase 1: Perple_X grid cells
        grid_cells = list(range(0, nr, self.PressStep))
        workers = max(1, min(parallel_workers, len(grid_cells)))
        if workers == 1:
            outs = [process_grid_cell(i) for i in grid_cells]
        else:
            with ThreadPoolExecutor(max_workers=workers) as ex:
                outs = list(ex.map(process_grid_cell, grid_cells))
        for i, out in zip(grid_cells, outs):
            outcome[i] = out

        # Phase 2: the cells in between, in order
        for i in range(0,self.nr):
            if i%self.PressStep == 0:
                Neq36,iceImpT = outcome[i]
                lastCell=self.grid[k,i]
                copy_rocks = bool(Neq36)
            else:
                heat_decay(i)
                Neq36,iceImpT=self.grid[k,i].cell_equilibrate(k,0,Yeq36,self.name,M_Cl,cell_jobs[i])
                if copy_rocks and self.copyRockComp(k,i,lastCell):
                    copied[i] = lastCell
                self.grid[k, i].reclassify()

            # If a perplex equilibration step was just completed, set the next step to conduct an ocean eqilibration step.
            if Neq36:
                self.eq36=Neq36
            # Grab impurities rejected from ice freezing
            for ii in iceImpT:
                if ii in iceImp:
                    iceImp[ii]+=iceImpT[ii]
                else:
                    iceImp[ii]=iceImpT[ii]

        aq_jobs = [job for jobs in cell_jobs for job in jobs]
        self.run_aq_jobs(aq_jobs)
        #self.check_mass_balance(k, "after decay and equilibrate")
        # swap impurities for water in another cell (eventually this needs to be updated to not be stupid)
        # Solutes rejected by freezing water go to the ocean: its lowest ocean cell, else the
        # mixed seafloor cell (the bottom of the ocean). With no liquid left they stay in the
        # ice, in the lowest ice cell (the freezing front).
        if iceImp:
            types = [self.grid[k,i].Celltype for i in range(self.nr)]
            target = next((i for i in range(self.nr) if types[i]==cellTypes.FLUID), None)
            if target is None:
                target = next((i for i in range(self.nr) if types[i]==cellTypes.MIXED), None)
            if target is not None:
                self.grid[k,target].AqComp, iceImp = matTrans.AddImpurities(self.grid[k,target].AqComp, iceImp)
            else:
                target = next((i for i in range(self.nr) if types[i]==cellTypes.ICE), self.nr-1)
                diagnostics.warn("impurities_into_ice",
                                 f"freezing water rejected solutes but no liquid water is left; they stay in the ice of cell {target}",
                                 impurities={e: float(v) for e, v in iceImp.items()})
                self.grid[k,target].IceComp, iceImp = matTrans.AddImpurities(self.grid[k,target].IceComp, iceImp)

        #self.check_mass_balance(k, "after add impurities to "+str(ind_ocean))


        # For all cells that aren't on the perplex equilibration grid, copy values from the nearest equilibration step.
        #if self.eq36:
        #    print(k)
        #    self.copyRockComp(k)
        #self.check_mass_balance(k, "after copy rock")


        E_A = self.total_energy(k)
        terms_A = self.cell_energy_terms(k)
        self.energy_step["residual_equilibrate"] += E_A - E0 - sum(terms_A.values())

        #### TRANSPORT MATERIAL
        self.extracts[k]=dict() 
        # Extract fluid generated by the Perplex equilibration, and then update the properties of the cell
        for i in range(0,self.nr):
            if i in copied:
                # (its grid cell, lower index, has already had its fluid extracted)
                extracted = self.releaseLikeGridCell(self.grid[k,i], copied[i])
            else:
                updateNeeded, extracted=matTrans.extractPoreFluid(self.grid[k,i])
            for j in extracted:
                if j in self.extracts[k]:
                    self.extracts[k][j]+=extracted[j]
                else:
                    self.extracts[k][j]=extracted[j]
            #self.grid[k,i].cell_updateProp(self.kTable,self.rhoTable,self.cpTable,self.perpTable)
            self.grid[k,i].Porosity = self.grid[k,i].calc_porosity(self.rhoTable,self.perpTable)
            #self.grid[k, i].Porosity = 1.0 - self.grid[k, i].getRockVolume() / self.grid[k, i].Vol
            #if updateNeeded:
            #    self.grid[k,i].cell_updateProp()  # Is this necessary? Why?
        #self.check_mass_balance(k, "after extract")

        # calc new porosity
        temp_por=0
        for i in range(0,self.nr):
            if i % self.PressStep == 0:
                self.grid[k,i].collapse_porosity(-1)
                temp_por = self.grid[k,i].Porosity
            else:
                self.grid[k, i].collapse_porosity(temp_por)

        #self.check_mass_balance(k, "after porosity collapse")


        # Differentiate the body if necessary (e.g., water from rock)
        #print(k)
        if self.checkNotFrozen(k):
            self.transportMaterial(k)
        #self.check_mass_balance(k, "after transport")

        #### UPDATE CELL PROPERTIES
        # Update cell properties after differentiation
        if True: #updateNeeded:
            for i in range(0,self.nr):    
                self.grid[k,i].cell_updateProp(self.kTable,self.rhoTable,self.cpTable,self.perpTable)
                self.grid[k, i].reclassify()

        #self.check_mass_balance(k, "after update props")
        E_B = self.total_energy(k)
        # Between E_A and E_B the cells' Cp is re-evaluated for their new composition and
        # temperature, at fixed temperature. That changes M*Cp*T but is not an energy change
        # (a reaction's energy is its enthalpy, carried by the latent_* terms), so it is
        # reported as info_cp_reevaluation and left out of the residuals.
        self.energy_step["info_cp_reevaluation"] += E_B - E_A - self.energy_step["residual_transport_heat"]
        #### TRANSFER HEAT
        # Do a thermal heat conduction step
        self.transferHeat(k)
        E_C = self.total_energy(k)
        terms = self.cell_energy_terms(k)
        accounted = sum(terms.values()) - sum(terms_A.values()) + sum(
            v for key, v in self.energy_step.items()
            if key in ("surface_conduction", "surface_ocean_cap", "residual_conduction"))
        self.energy_step["residual_heat_other"] += E_C - E_B - accounted

        #### UPDATE BULK PROPERTIES
        # Update the bulk properties of the full grid
        self.updateBulk(k)

        #self.check_mass_balance(k, "after temp and bulk")

        # Isotopes that follow a parent element: re-derive them after transport and mass
        # updates, so the stored state always matches the parent elements (squishRocks'
        # rescaling of RIComp does not apply to them)
        if self.tied_isotopes:
            for i in range(self.nr):
                self.set_tied_isotopes(self.grid[k,i], self.times[k])

        E_D = self.total_energy(k)
        self.energy_step["residual_mass_update"] += E_D - E_C

        # Copy cells into next time step
        for i in range(0,self.nr):
            if self.grid[k+1,i] is None:
                self.grid[k+1,i] = gridCell()
            self.grid[k+1,i].copy_cell(self.grid[k,i],self.times[k+1])

        E_next = self.total_energy(k+1)
        self.energy_step["residual_copy"] += E_next - E_D
        entry = dict(terms)
        entry.update(self.energy_step)
        entry["E_start"], entry["E_end"] = E0, E_next
        physical = sum(v for key, v in entry.items() if key in ENERGY_PHYSICAL_TERMS)
        info = sum(v for key, v in entry.items() if key.startswith("info_"))
        entry["residual_total"] = E_next - E0 - physical - info
        self.energy_log.append(entry)

        self.check_mass_balance(k+1, "after time step %d" % k)


    def set_initial_minerals(self, names, rows):
        """
           Give every cell's rock this mineral assemblage at the start (from
           free_water_to_ice), so its density, heat capacity and conductivity come from
           its minerals
        """
        for i in range(self.nr):
            self.grid[0,i].RockPhases = np.array(names)
            self.grid[0,i].RockPhaseDat = [dict(r) for r in rows]

    def hydrothermal_conductivity(self, k, Tcond):
        """
           Conductivities for this step's conduction with hydrothermal convection: each
           porous, water-filled rock layer's cells get Nu times their conductivity (see
           hydrothermal_params). Records each layer's (bottom cell, top cell, Ra, Nu) in
           self.hydro_layers.
        """
        K = np.array(Tcond, dtype=float)
        self.hydro_layers = []
        n = self.nr
        cells = [self.grid[k,i] for i in range(n)]
        wet = [c.Celltype == cellTypes.ROCK and c.Porosity > 0 and c.Temp > 273.15
               and c.getWaterMass() > 0 for c in cells]
        M_in = np.cumsum([c.Mass for c in cells])      # mass inside each cell's top
        p = hydrothermal_params
        i = 0
        while i < n - 1:
            if not wet[i]:
                i += 1
                continue
            a = i
            while i + 1 < n - 1 and wet[i + 1]:
                i += 1
            b = i
            i += 1
            H = cells[b].Top - cells[a].Bot
            dT = cells[a].Temp - cells[b + 1].Temp
            if H <= 0 or dT <= 0:
                self.hydro_layers.append((a, b, 0.0, 1.0))
                continue
            Tm = 0.5 * (cells[a].Temp + cells[b + 1].Temp)
            r_mid = 0.5 * (cells[a].Bot + cells[b].Top)
            mid = a + int(np.searchsorted([c.Top for c in cells[a:b+1]], r_mid))
            g = 6.674e-11 * M_in[min(mid, b)] / r_mid**2
            k_rock = float(np.mean(Tcond[a:b+1]))
            kappa_m = k_rock / (1000.0 * 4200.0)
            Ra = 1000.0 * g * water_expansivity(Tm) * p["permeability"] * H * dT / (water_viscosity(Tm) * kappa_m)
            Nu = max(1.0, (Ra / p["Ra_crit"]) ** p["exponent"]) if Ra > 0 else 1.0
            K[a:b+1] *= Nu
            self.hydro_layers.append((a, b, Ra, Nu))
        return K

    def total_energy(self, k):
        """
           Energy of the body at step k for the energy budget (J): gridCell.energy summed
           over all cells but the fixed-temperature surface cell
        """
        return sum(self.grid[k,i].energy() for i in range(self.nr-1))

    def cell_energy_terms(self, k):
        """
           The cells' energy terms recorded so far this step (gridCell.energy_terms), summed
           in cell order (surface cell excluded)
        """
        out = _collections.Counter()
        for i in range(self.nr-1):
            for key, v in self.grid[k,i].energy_terms.items():
                out[key] += v
        return out

    def run_aq_jobs(self, jobs):
        """
           Run queued EQ3/6 calculations, several at a time (parallel_workers), and store
           each result on its cell. Each cell uses its own input/output files, so the
           runs are independent and the results do not depend on the number of workers.
        """
        if not jobs:
            return
        workers = max(1, min(parallel_workers, len(jobs)))
        if workers == 1:
            results = [fn(*args) for _, _, fn, args in jobs]
        else:
            with ThreadPoolExecutor(max_workers=workers) as ex:
                futures = [ex.submit(fn, *args) for _, _, fn, args in jobs]
                results = [f.result() for f in futures]  # re-raises the first failure
        for (cell, kind, _, _), result in zip(jobs, results):
            cell.apply_aq_result(kind, result)

    def checkNotFrozen(self,k):
        for i in range(0,self.nr):
            if self.grid[k,i].Celltype==2: # change to activate once body has differentiated
                return True
            if self.grid[k,i].Celltype==4:
                for j in range(0,self.nr):
                    if j>1:
                        if self.grid[k,j].Celltype==0 and self.grid[k,j-1].Celltype==3:
                            return False
        return True

    def transferHeat(self,k):
        """
           Does a thermal heat conduction step, dynamically calculates what the next time step should be.
        """
        temp = np.array([self.grid[k,i].Temp for i in range(0,self.nr)])   # Grabs an array of the current temps of all the cells
        Cp =np.array([self.grid[k,i].Cp for i in range(0,self.nr)])        # Grabs an array of the current Cp of all cells
        Tcond = np.array([self.grid[k,i].TCond for i in range(0,self.nr)]) # Grabs an array of the current thermal conductivity of all cells
        rho = np.array([self.grid[k,i].Dens for i in range(0,self.nr)])    # Grabs an array of the density of all cells
        Rs = np.array([self.grid[k,i].Bot for i in range(0,self.nr)])      # Is this right??? Use average of top and bottom?
        
        # Do a thermal conduction step and calculate the time step
        n = self.nr
        M = np.array([self.grid[k,i].Mass for i in range(n)])
        if conduction_scheme == "legacy":
            temp2, dtime = ThermalConduction.thermalCondStep(temp,Cp,Tcond,rho,Rs,k,self.times[k])
            # heat conducted into the fixed surface cell (finite-volume estimate across its
            # lower boundary, time-centred)
            top, bot = self.grid[k,n-2], self.grid[k,n-1]
            dist = 0.5*(top.Top-top.Bot) + 0.5*(bot.Top-bot.Bot)
            T_mid = 0.5*(temp[n-2]+temp2[n-2])
            F_surf = 4*np.pi*bot.Bot**2 * 0.5*(Tcond[n-2]+Tcond[n-1]) * (T_mid-temp[n-1]) / dist * dtime
        else:
            dtime = ThermalConduction.timeStep(Cp, Tcond, rho, Rs, self.times[k],
                                                early_time_step_myr, time_step_factor)
            Tops = np.array([self.grid[k,i].Top for i in range(n)])
            K_eff = self.hydrothermal_conductivity(k, Tcond) if hydrothermal else Tcond
            temp2 = ThermalConduction.finiteVolumeStep(temp, Cp, K_eff, M, Rs, Tops, dtime)
            F_surf = ThermalConduction.last_surface_heat

        # Energy budget: the conduction step's own change against the heat it sent to the
        # surface cell (zero residual for the finite-volume scheme)
        dE_cond = float(np.sum((M*Cp*(temp2-temp))[:n-1]))
        self.energy_step["surface_conduction"] -= F_surf
        self.energy_step["residual_conduction"] += dE_cond + F_surf
        
        # determine how to distribute the temperature change from thermal conduction to account for latent heat.
        # This is not a good way to do it and should be fixed in the future. Currently, if heat is moved into a cell, the heat is first used 
        # to take away heat in the latent heat buffer.
        self.times=np.append(self.times,self.times[k]+dtime)
        for i in range(0,self.nr):
            dT=temp2[i]-self.grid[k,i].Temp
            latentT=(self.grid[k,i].latentHeat/self.grid[k,i].Mass/self.grid[k,i].Cp)
            latentF = (self.grid[k, i].latentFreeze / self.grid[k, i].Mass / self.grid[k, i].Cp)
            # this logic can be simplified:
            if dT>0:
                if latentT>dT:
                    self.grid[k,i].latentHeat=self.grid[k,i].latentHeat-(dT*self.grid[k,i].Mass*self.grid[k,i].Cp)
                    dT=0
                else:
                    dT=dT-latentT
                    self.grid[k,i].latentHeat=0
            if dT<0 and latentT<0:
                if latentT<dT:
                    self.grid[k,i].latentHeat=self.grid[k,i].latentHeat-(dT*self.grid[k,i].Mass*self.grid[k,i].Cp)
                    dT=0
                else:
                    dT=dT-latentT
                    self.grid[k,i].latentHeat=0
            if dT<0 and latentF>0:
                if latentF>abs(dT):
                    self.grid[k, i].latentFreeze=self.grid[k, i].latentFreeze+(dT * self.grid[k, i].Mass * self.grid[k, i].Cp)
                    #print(dT)
                    dT=0
                    #print(dT)
                    #print(latentF)
                else:
                    #print(dT)
                    dT=dT+latentF
                    self.grid[k, i].latentFreeze = 0
                    #print(dT)
                    #print(latentF)
            self.grid[k,i].Temp=self.grid[k,i].Temp+dT
            # the MIXED seafloor cell, and pore water in ROCK cells, freeze or melt
            # partially at their water's freezing point
            c = self.grid[k,i]
            if c.Celltype==cellTypes.MIXED or (c.Celltype==cellTypes.ROCK and (c.h2o_mass() > 0 or c.getIceMass() > 0)):
                c.mixed_phase_change()

        self.ocean_heat(k)

    def pass_heat_up(self, k, i, Q):
        """Heat Q (J, >= 0) leaves cell i upward: it pays what the cell above owes, then
           warms it; heat reaching the fixed-temperature surface cell is lost"""
        if Q <= 0:
            return
        if i+1 < self.nr-1:
            up = self.grid[k,i+1]
            Q = up.pay_latent(Q)
            up.Temp += Q/(up.Mass*up.Cp)
        else:
            self.energy_step["surface_ocean_cap"] -= Q

    def ocean_heat(self, k):
        """
           The ocean convects: each ocean (a run of FLUID cells) is held at the freezing
           point of its water, and its ice-water interface is its top cell, the only ocean
           cell that holds ice. (This runs after all cells have taken their conduction step.)
           For each ocean:
             1. ice floats: ice in the cells below the interface trades places with water
                in the cells above it, from the top down (equal masses; both at the same
                temperature, so no heat is involved);
             2. heat above or below the freezing point in the ocean's other cells, and the
                heat above it in the MIXED seafloor cell, is carried up to the interface
                cell, bottom to top; on the way, heat pays what each cell still owes for
                melting (latentHeat, e.g. from melted crust);
             3. the interface cell pays what it owes, then melts ice or freezes water to
                stay at the freezing point. Heat left when all its ice has melted goes to
                the cell above; if all its water freezes, its solutes go to the ocean below,
                and it cools further.
           Ice and crust (ICE, UNDIFF) cells touching an ocean melt at its freezing point
           at the next step (melt_point); other cells' ice melts at 273.15 K.
           A MIXED cell with no ocean above it is held at or below 273.15 K, its heat above
           that going to the cell above, as before.
        """
        n = self.nr
        types = [self.grid[k,i].Celltype for i in range(n)]
        blocks, i = [], 0
        while i < n-1:
            if types[i] == cellTypes.FLUID:
                j = i
                while j+1 < n-1 and types[j+1] == cellTypes.FLUID:
                    j += 1
                blocks.append((i, j))
                i = j+1
            else:
                i += 1
        seafloor = set()
        for i in range(n):
            self.grid[k,i].melt_point = 273.15
        for b, t in blocks:
            if b > 0 and types[b-1] == cellTypes.MIXED:
                seafloor.add(b-1)
            T_oc = self.ocean_block(k, b, t)
            # ice and crust touching this ocean melt at its freezing point
            for i in (b-1, t+1):
                if 0 <= i < n-1 and types[i] in (cellTypes.ICE, cellTypes.UNDIFF):
                    self.grid[k,i].melt_point = T_oc
        for i in range(n-1):
            cell = self.grid[k,i]
            if types[i] == cellTypes.MIXED and i not in seafloor and cell.Temp > 273.15:
                Q = (cell.Temp-273.15)*cell.Mass*cell.Cp
                cell.Temp = 273.15
                self.pass_heat_up(k, i, cell.pay_latent(Q))

    def ocean_block(self, k, b, t):
        """One ocean, cells b..t (t its ice-water interface); see ocean_heat"""
        L = L_ICE
        cells = [self.grid[k,i] for i in range(b, t+1)]
        top = cells[-1]
        # 1. ice floats to the top of the ocean
        j = len(cells)-1
        for a, c in enumerate(cells):
            while c.getIceMass() > 0 and j > a:
                tgt = cells[j]
                w = tgt.h2o_mass()
                if w <= 0:
                    j -= 1
                    continue
                I = c.getIceMass()
                m = min(I, w)
                f, g = m/I, m/w
                for el in list(c.IceComp):
                    dm = c.IceComp[el] if f >= 1.0 else c.IceComp[el]*f
                    c.IceComp[el] -= dm
                    tgt.IceComp[el] = tgt.IceComp.get(el, 0.0) + dm
                for el in ("H", "O"):
                    dm = tgt.AqComp.get(el, 0.0) if g >= 1.0 else tgt.AqComp.get(el, 0.0)*g
                    tgt.AqComp[el] = tgt.AqComp.get(el, 0.0) - dm
                    c.AqComp[el] = c.AqComp.get(el, 0.0) + dm
                if f >= 1.0:
                    c.IceComp = {}
                if g >= 1.0:
                    j -= 1
        # 2. the ocean's temperature: the freezing point of its water
        water = {}
        for c in cells:
            for el, v in c.AqComp.items():
                water[el] = water.get(el, 0.0) + v
        # (from the composition per kg: the freezing point depends only on concentrations,
        # and refactor_water's mass check is absolute)
        W = sum(water.values())
        if W > 0 and water.get("H", 0.0) + water.get("O", 0.0) > 0:
            T_oc = calcFreezePoint(aqStep.refactor_water({el: v/W for el, v in water.items()}))
        else:
            T_oc = 273.15
        Q = 0.0
        if b > 0 and self.grid[k,b-1].Celltype == cellTypes.MIXED:
            s = self.grid[k,b-1]
            if s.Temp > T_oc:
                q = (s.Temp-T_oc)*s.Mass*s.Cp
                s.Temp = T_oc
                Q += s.pay_latent(q)
        for c in cells[:-1]:
            Q += (c.Temp-T_oc)*c.Mass*c.Cp
            c.Temp = T_oc
            if Q > 0:
                Q = c.pay_latent(Q)
        # 3. the interface cell
        C = top.Mass*top.Cp
        top.Temp += Q/C
        q = (top.Temp-T_oc)*C
        if q > 0:
            q = top.pay_latent(q)
            m = top.melt_ice(q/L)
            top.energy_terms["latent_melt"] -= m*L
            q -= m*L
            top.Temp = T_oc
            self.pass_heat_up(k, t, q)
        elif q < 0:
            need = -q/L
            h0 = top.h2o_mass()
            m = top.freeze_water(need)
            top.energy_terms["latent_freeze"] += m*L
            top.Temp = T_oc + (q + m*L)/C
            # Solutes are rejected by the ice and mix into the ocean below, in proportion to
            # the water frozen, so the interface's remaining water keeps the ocean's
            # composition. If all its water has frozen and there is no ocean below, its
            # solutes stay in the ice.
            below = self.grid[k,t-1] if t > 0 and (t-1 >= b or self.grid[k,t-1].Celltype == cellTypes.MIXED) else None
            frac = 1.0 if need >= h0 else (m/h0 if h0 > 0 else 0.0)
            if frac > 0 and (below is not None or frac >= 1.0):
                sol = {el: (v if frac >= 1.0 else v*frac) for el, v in top.AqComp.items()
                       if el not in ("H", "O") and v != 0}
                for el, v in sol.items():
                    top.AqComp[el] -= v
                dest = below.AqComp if below is not None else top.IceComp
                for el, v in sol.items():
                    dest[el] = dest.get(el, 0.0) + v
                # the solutes take their heat with them (cell masses are updated here, as
                # updateBulk would at the end of the step)
                ms = sum(sol.values())
                if below is not None and ms > 0:
                    below.Temp = (below.Mass*below.Cp*below.Temp + ms*top.Cp*top.Temp) / ((below.Mass+ms)*below.Cp)
                    below.Mass += ms
                    top.Mass -= ms
            if frac >= 1.0:
                top.AqComp = {}
                top.AqSpec, top.AqAct, top.AqGas, top.AqMin = {}, {}, {}, {}
                top.pH = top.pH2 = np.nan
        return T_oc


    def transportMaterial(self,time_step):
        """
           This function decides if material needs to move. E.g., if fluid is beneath rock, differentiate it.
        """
        topB=self.nr            # Top of the rock and ocean
        bottomB=0         # Bottom of the rock
        #iceBot=self.nr
        #for i in range(0,self.nr):
        #    if self.grid[time_step,i].Celltype==cellTypes.UNDIFF:  # THIS MUST BE WRONG!!!!!!!!!!!
        #        topB=i    # find the top of the rocky mantle
        #    if self.grid[time_step,i].Celltype==cellTypes.ICE:
        #        break     # Stop looking if we reach ice
                
            # Not necessary anymore? What if we eventually get to rock/metal differentiation?
            #if self.grid[time_step,i].Celltype==cellTypes.ROCK:
            #    bottomB=i

        # differentiate all cells beneath the ocean. Does this always need to be done? Only should be done after an equilibrium change?
        if topB>bottomB: #and topB<IceBot:
            tau = pore_mixing_timescale_yr * Decay.YR
            if tau <= 0:
                phi = 1.0
            else:
                dt = self.times[time_step] - self.times[time_step-1] if time_step > 0 else 0.0
                phi = -np.expm1(-dt / tau)
            heat = self.material_heat(time_step, topB)
            aqCopy, rockCopy, phaseDatCopy, phasesCopy=matTrans.differentiate(self.grid[time_step,:],topB,bottomB,phi)
            for i in range(0,topB): 
                self.grid[time_step,i].RockComp=rockCopy[i]
                self.grid[time_step,i].RockPhaseDat=phaseDatCopy[i]
                self.grid[time_step,i].RockPhases=phasesCopy[i]
                self.grid[time_step,i].AqComp=aqCopy[i]
            received = self.move_material_heat(time_step, topB, heat, phi, move_heat_with_material)
            # energy budget: heat of the material before transport vs after (all cells but
            # the surface cell); zero when heat moves with the material
            m = min(topB, self.nr-1)
            H_before = sum((b["R"]*b["cr"] + b["W"]*b["cw"] + b["I"]*b["ci"])*b["T"] for b in heat[:m])
            H_after = sum(C*self.grid[time_step,i].Temp for i, (E, C) in enumerate(received[:m]))
            self.energy_step["residual_transport_heat"] += H_after - H_before
                #self.grid[time_step,i].OrgComp=orgCopy[i]


    def material_heat(self, k, n):
        """
           Before transport: each cell's rock, water and ice masses, its temperature, and
           their specific heats there (the same functions that make up the cell's Cp), and
           whether its rock can move (undifferentiated rock stays in place)
        """
        out = []
        for i in range(n):
            c = self.grid[k,i]
            R, W, I = c.getRockMass(), c.getWaterMass(), c.getIceMass()
            cr = LookupProps.calcHeatCap(self.cpTable, self.perpTable, c.Press, c.Temp, c.RockPhases,
                                         c.RockPhaseDat, {}, {}, R, c.RockComp) if R > 0 else 0.0
            cw = LookupProps.calcHeatCap(self.cpTable, self.perpTable, c.Press, c.Temp, [], [],
                                         {}, c.AqComp, W, {}) if W > 0 else 0.0
            ci = LookupProps.calcHeatCap(self.cpTable, self.perpTable, c.Press, c.Temp, [], [],
                                         c.IceComp, {}, I, {}) if I > 0 else 0.0
            out.append(dict(R=R, W=W, I=I, T=c.Temp, cr=cr, cw=cw, ci=ci,
                            fixed_rock=(c.Celltype == cellTypes.UNDIFF)))
        return out

    def move_material_heat(self, k, n, before, phi, apply=True):
        """
           After transport (matTrans.differentiate): set each cell's temperature so that the
           heat of the rock and water it received is conserved. Rock is compacted in order
           (squishRocks), so each cell's new rock is mapped by cumulative mass onto the rock
           it came from; undifferentiated rock stays in place. Water's heat follows the net
           movement of water, mapped in order the same way (as distributeWaterParcels moves
           it); mixing of dissolved species between pore water and the ocean (phi) moves no
           heat. Ice does not move. The fixed-temperature surface cell keeps its temperature.
           Returns (heat received, heat capacity) of each cell (J, J/K); sets the cells'
           temperatures only if apply.
        """
        def mapped(src_m, src_cT, src_c, dst_m):
            # cumulative-mass mapping of ordered material: (sum m*c*T, sum m*c) per destination
            out, j, left = [], 0, (src_m[0] if src_m else 0.0)
            for m in dst_m:
                need, e, c = m, 0.0, 0.0
                while need > 1e-9 * max(m, 1.0) and j < len(src_m):
                    take = min(need, left)
                    if src_m[j] > 0:
                        e += take * src_cT[j]; c += take * src_c[j]
                    need -= take; left -= take
                    if left <= 1e-12 * max(src_m[j], 1.0):
                        j += 1
                        left = src_m[j] if j < len(src_m) else 0.0
                out.append((e, c))
            return out

        cells = [self.grid[k,i] for i in range(n)]
        movable = [i for i in range(n) if not before[i]["fixed_rock"]]
        rock = mapped([before[i]["R"] for i in movable], [before[i]["cr"]*before[i]["T"] for i in movable],
                      [before[i]["cr"] for i in movable], [cells[i].getRockMass() for i in movable])
        rock_heat = {i: rock[a] for a, i in enumerate(movable)}
        for i in range(n):
            if before[i]["fixed_rock"]:
                R = cells[i].getRockMass()
                rock_heat[i] = (R*before[i]["cr"]*before[i]["T"], R*before[i]["cr"])
        # Water: heat follows the net movement of water (in order, as distributeWaterParcels
        # moves it). The exchange of dissolved species by mixing (phi) does not move heat:
        # heat carried by water circulating through the rock is a separate process
        # (hydrothermal heat transport).
        wet = [i for i in range(n) if before[i]["W"] > 0]
        water_heat = mapped([before[i]["W"] for i in wet], [before[i]["cw"]*before[i]["T"] for i in wet],
                            [before[i]["cw"] for i in wet], [cells[i].getWaterMass() for i in range(n)])
        received = []
        for i in range(n):
            er, cr = rock_heat.get(i, (0.0, 0.0))
            ew, cw = water_heat[i]
            I = cells[i].getIceMass()
            ei, ci = I*before[i]["ci"]*before[i]["T"], I*before[i]["ci"]
            C = cr + cw + ci
            received.append((er + ew + ei, C))
            if apply and C > 0 and i < self.nr-1:
                cells[i].Temp = (er + ew + ei)/C
        return received

    def copyRockComp(self,k,i,last_cell):
        """
           Gives a cell that is not on the Perple_X grid the mineral assemblage of the grid
           cell below it (last_cell). Its pore water is not merged into the rock. (Merging
           all of it, then extracting fluid at the grid cell's fluid fraction, left any pore
           water beyond that fraction in the rock as H and O with no mineral to hold it.)
           The rock's exchange with its pore water is set by releaseLikeGridCell.
           Returns True if the cell was updated (rock cells only).
        """

        if self.grid[k, i].Celltype not in (cellTypes.ROCK, cellTypes.MIXED):
            return False

        e0 = self.grid[k, i].energy()
        self.grid[k, i].RockPhaseDat = last_cell.RockPhaseDat.copy()
        self.grid[k, i].RockPhases = last_cell.RockPhases
        self.grid[k, i].lastEquil = last_cell.lastEquil
        self.grid[k, i].Porosity = last_cell.Porosity
        self.grid[k, i].lastEnthalpy = last_cell.lastEnthalpy
        self.grid[k, i].doUpdate = last_cell.doUpdate
        # The copied cell undergoes the grid cell's reactions: when the grid cell's Perple_X
        # step gave a reaction heat this step, the copied cell gets the same heat per kg of
        # its own rock and water. (Before, it took the grid cell's whole pending buffers per
        # unit mass, replacing its own, every step.)
        c = self.grid[k, i]
        if last_cell.perplex_ran:
            m_sys = sum(v for e, v in c.RockComp.items() if e not in rock_bound_elements) + \
                    sum(v for e, v in c.AqComp.items() if not is_dissolved_only(e))
            c.latentHeat += last_cell.rxn_heat_per_kg*m_sys
            if c.latentHeat < 0:
                c.HtoAdd += -c.latentHeat
                c.latentHeat = 0
        c.energy_terms["latent_copied"] += c.energy() - e0
        return True

    def releaseLikeGridCell(self, cell, grid_cell):
        """
           Fluid exchanged by the rock of a cell that copied its minerals from grid_cell
           (copyRockComp): for each element of the grid cell's fluid phase(s), the cell's
           rock is brought to the grid cell's solid rock composition, relative to the
           elements that are not in the fluid. It releases any excess to its pore water,
           and takes up a deficit from its pore water only as far as the pore water has it
           (as Perple_X does for the grid cell when it equilibrates rock plus pore water).
           The fluid phases are then removed from the copied phase list, as
           matTrans.extractPoreFluid does for grid cells. Returns {element: kg released}.
        """
        fluids = [n for n, p in enumerate(cell.RockPhases) if str(p) in ("F_rs", "F_1_rs", "F_2_rs", "F_3_rs")]
        fl_els = set()
        for n in fluids:
            fl_els |= {e for e, v in cell.RockPhaseDat[n].items()
                       if e in cell.RockComp and isinstance(v, (int, float)) and v > 0 and e != "wt%"}
        released = {}
        if fl_els:
            def ref(rock):
                return sum(v for e, v in rock.items() if e not in fl_els and not is_organic(e)
                           and e not in rock_bound_elements)
            r_grid, r_cell = ref(grid_cell.RockComp), ref(cell.RockComp)
            if r_grid > 0 and r_cell > 0:
                for e in sorted(fl_els):
                    excess = cell.RockComp[e] - grid_cell.RockComp.get(e, 0.0) / r_grid * r_cell
                    if excess < 0:
                        # uptake, as Perple_X does for the grid cell: limited to the
                        # cell's own (native) pore water
                        excess = -min(-excess, cell.AqComp.get(e, 0.0))
                    if excess != 0:
                        cell.RockComp[e] -= excess
                        cell.AqComp[e] = cell.AqComp.get(e, 0.0) + excess
                        released[e] = excess
        for n in sorted(fluids, reverse=True):
            cell.RockPhases = np.delete(cell.RockPhases, n)
            del cell.RockPhaseDat[n]
        return released

    def updateBulk(self,time_step):
        """
           Update the bulk properties of the model
        """
        bot=0
        for i in range(0,self.nr):
            bot=self.grid[time_step,i].calc_thickness(bot)  # update the radii of the cells
            self.radii[i]=self.grid[time_step,i].Bot
            self.grid[time_step,i].calc_vol()               # update the volume of each cell
            self.grid[time_step,i].calc_Mass()              # update the mass of each cell
        self.Radius = self.grid[time_step, -1].Top
        self.calc_press(time_step)                          # update the pressure in each cell
    

    def get_aq_mass(self,t_step):
        """
            Return mass of all fluid in all cells
        """
        aq_mass=0
        for i in range(0,self.nr):
            aq_mass+=self.grid[t_step,i].getAqMass()
        return aq_mass

    def get_mass_balance(self,t_step):
        """
            Adds up the mass of all elements in all the grid cells (leached amounts are
            counted with their element; organic entries are kept separate).
        """
        el_dict={}
        for i in range(0,self.nr):
            for j in self.grid[t_step,i].RockComp:
                self.add_el_to_dict(el_dict, j,self.grid[t_step,i].RockComp[j])
            for j in self.grid[t_step, i].AqComp:
                self.add_el_to_dict(el_dict, base_element(j),self.grid[t_step,i].AqComp[j])
            for j in self.grid[t_step, i].IceComp:
                self.add_el_to_dict(el_dict, base_element(j),self.grid[t_step,i].IceComp[j])
        return el_dict
    def check_mass_balance(self,t_step,message):
        """
            Checks if mass of elements adds up correctly
        """
        current_els=self.get_mass_balance(t_step)
        for i in current_els:
            start = self.mass_balance_check.get(i, 0.0)
            scale = max(abs(start), 1e-12 * self.Mass)  # elements starting at zero
            drift = abs(current_els[i] - start) / scale
            if drift > mass_balance_rtol:
                diagnostics.warn("mass_balance:" + i,
                                 f"{message}: total {i} is {current_els[i]:.9g} kg, started at "
                                 f"{start:.9g} kg (relative drift {drift:.2e})")


    def add_el_to_dict(self,d,el,val):
        """
            helper to add element to dictionary whether it's in the dictionary already or not
        """
        if el in d:
            d[el]+=val
        else:
            d[el]=val
        return d

    ##############################
    # Functions to be used by user
    ##############################
   
 
    def runModel(self):
        """
            After initializing the simulation grid and composition of a WOW.planet() object using the initialize_comp()
            function, execute runModel() to simulate the bodies evolution.
            This function runs the timeStep() function until the end time is reached or the max number of time steps
            have been taken.
           Inputs: none
           Outputs: none
            Analyze the outputs of the simulation by using the built-in plotting functions or interrogating the object's
            properties.
        """
        i=0
        while self.times[-1] < self.endTime and i<self.nt-1: #i in range(0,nt-1):
            self.timeStep(i)
            if not self.times[-1] < self.endTime:
                self.nt=i
            i=i+1
    

    def set_tied_isotopes(self, cell, time):
        """
           Set a cell's radioisotopes that follow a parent element (mass fractions of the cell)
           from the parent's mass in rock, water and ice, using the isotope/parent ratio
           decayed to the given time (seconds after CAIs).
        """
        for iso, (parent, ratio0) in self.tied_isotopes.items():
            lk = parent + LEACHED_SUFFIX
            m = (cell.RockComp.get(parent, 0.0) + cell.AqComp.get(parent, 0.0) + cell.IceComp.get(parent, 0.0)
                 + cell.AqComp.get(lk, 0.0) + cell.IceComp.get(lk, 0.0))
            ratio = Decay.calcDecayFrac(iso, ratio0, time)
            cell.RIComp[iso] = m / cell.Mass * ratio if cell.Mass > 0 else 0.0

    def initialize_comp(self,name,initIceComp,initRockComp, initRIComp, initTemp, initRho, initK, initCp):
        """
           Initializes the composition of the model.
           Inputs:
            name - name of the model (string)
            initIceComp - elemental abundances in icy component (dictionary: key is an element string, e.g., "Al", and
                          the value is that element's mass fraction).
            initRockComp - elemental abundances in rocky component (dictionary: key is an element string, e.g., "Al",
                           and the value is that element's mass fraction)
                    NOTE: all the items of the initIceComp and initRockComp dictionaries, together, must sum to 1.0.
            initRIComp - abundances of radioisotopes (dictionary: key is an isotope string [see list in decay.py], and
                         the value is that isotopes abundance in mole fraction)
            initTemp - Initial temperature of the body, homogeneous throughout, and also the surface boundary condition
            initRho - Initial density of the body's interior. Gets updated after the first composition evaluation step.
            initK - Initial thermal conductivity of the body's interior.
            initCP - Initial heat capacity of the body's interior.
        """
        self.name=name
        self.grid[0,0].IceComp=initIceComp
        self.grid[0,0].RockComp=initRockComp
        #self.grid[0,0].OrgComp=initOrgComp
        #self.grid[0,0].OrigOrgMass=initOrgMass
        # Isotopes whose parent element is in the composition follow it (set_tied_isotopes):
        # their initial abundance becomes a fixed fraction of the parent at CAI formation
        self.tied_isotopes = {}
        for iso, parent in isotope_parents.items():
            parent_total = initRockComp.get(parent, 0.0) + initIceComp.get(parent, 0.0)
            if iso in initRIComp and parent_total > 0:
                self.tied_isotopes[iso] = (parent, initRIComp[iso] / parent_total)
        initRIComp = {i: v for i, v in initRIComp.items() if i not in self.tied_isotopes}
        self.grid[0,0].RIComp=initRIComp
        self.grid[0,0].Temp=initTemp
        self.grid[0,0].Dens=initRho
        self.grid[0,0].TCond=initK
        self.grid[0,0].Cp=initCp
        self.grid[0,0].TempStep=self.TempStep
        self.boundTemp=initTemp
        for i in range(1,self.nr):
            self.grid[0,i].copy_cell(self.grid[0,0],self.times[0])
            self.grid[0,i].ind=i
            self.grid[0,i].Bot=self.radii[i]
            self.grid[0,i].Top=self.radii[i+1]
            self.grid[0,i].calc_vol()
            self.grid[0,i].calc_den_Mass() ### FIXXXXXXXXXXXXX
            for j in self.grid[0,i].IceComp:
                self.grid[0,i].IceComp[j]=self.grid[0,i].IceComp[j]*self.grid[0,i].Mass
            for j in self.grid[0,i].RockComp:
                self.grid[0,i].RockComp[j]=self.grid[0,i].RockComp[j]*self.grid[0,i].Mass
            self.grid[0,i].Porosity=0# 1-self.grid[0,i].getRockMass()/self.grid[0,i].Mass
        

        self.grid[0,0].Bot=0
        self.grid[0,0].Top=self.radii[1]
        self.grid[0,0].calc_vol()
        self.grid[0,0].calc_den_Mass()
        for j in self.grid[0,0].IceComp:
            self.grid[0,0].IceComp[j]=self.grid[0,0].IceComp[j]*self.grid[0,0].Mass
        for j in self.grid[0,0].RockComp:
            self.grid[0,0].RockComp[j]=self.grid[0,0].RockComp[j]*self.grid[0,0].Mass
        self.Mass=self.calc_mass(0)
        self.calc_press(0)
        self.grid[0, 0].Porosity=0# 1-self.grid[0,0].getRockMass()/self.grid[0,0].Mass

        self.mass_balance_check=self.get_mass_balance(0)
        if "IOM" not in self.mass_balance_check:
            self.mass_balance_check["IOM"]=0

    ##### Plotting functions

    def plotAttribute(self,att,tit):
        """
            Plots an attribute of a WOW model as it changes over time and radius. Makes a 2D, filled contour plot.
            inputs:
             att - The attribute to be plotted (String. Must be a non-dictionary attribute in the WOW.Planet class)
             tit - Title of the plot (String)
        """
        matplotlib.rcParams.update({'font.size': 22})
        data = np.zeros((self.nt,self.nr))
        for i in range(self.nr):
            for j in range(self.nt):
                data[j][i]=getattr(self.grid[j][i], att)
        f=plt.figure(figsize=(10,6))

        xi = np.zeros([self.nt, self.nr])
        yi = np.zeros([self.nt, self.nr])

        for i in range(0, self.nt):
            for j in range(0, self.nr):
                xi[i, j] = self.times[i] / Decay.YR / 10 ** 6
                yi[i, j] = self.grid[i, j].Top/1000

        # xi=self.times/Decay.YR/10**6
        # yi=self.radii[0:-1]/1000
        zi = np.transpose(data)
        xi = np.transpose(xi)
        yi = np.transpose(yi)

        CS1 = plt.contour( xi,yi,zi, 15, linewidths=2.0, colors='black', linestyles='dashed' )

        # labels on a subset of the major contour lines
        #labeled_levels = [ x for x in major_levels ]
        #clabels = plt.clabel( CS1, labeled_levels, fmt='%.0f', fontsize=12 )
        #for label in clabels:
        #    label.set_rotation(-90)

        CS3 = plt.contourf(xi,yi,zi, 25) #,vmin=vmin,vmax=vmax,cmap=JCmap) # Fix to use correct radii
        plt.colorbar()
        plt.xlabel('Time (Myr)')
        plt.ylabel('Radius (km)')
        plt.title(tit)
        return f
        

    def plotTemp(self,att,tit):
        """
            Plots the temperature of the body over time
            inputs:
             att - attribute to plot (use "Temp")
             tit - title of the plot (String)
        """
        matplotlib.rcParams.update({'font.size': 22})
        data = np.zeros((self.nt,self.nr))
        for i in range(self.nr):
            for j in range(self.nt):
                data[j][i]=getattr(self.grid[j][i], att)
        f=plt.figure(figsize=(10,6))
        #print(np.shape(self.radii[0:-1]))
        #print(np.shape(self.times))
        #print(np.shape(self.grid))
        vmin, vmax, JCmap = gmt_colormap()

        major_levels = [*range(300, 2300, 100)]
        #major_levels = [100,200,273] + major_levels
        major_levels = [100,200] + major_levels
        minor_levels = [ x for x in range(100, 1800, 25) if x not in major_levels ]

        xi = np.zeros([self.nt, self.nr])
        yi = np.zeros([self.nt, self.nr])

        for i in range(0, self.nt):
            for j in range(0, self.nr):
                xi[i, j] = self.times[i] / Decay.YR / 10 ** 6
                yi[i, j] = self.grid[i, j].Top/1000

        # xi=self.times/Decay.YR/10**6
        # yi=self.radii[0:-1]/1000
        zi = np.transpose(data)
        xi = np.transpose(xi)
        yi = np.transpose(yi)

        CS1 = plt.contour( xi,yi,zi, levels=major_levels, linewidths=2.0, colors='black', linestyles='dashed' )

        # labels on a subset of the major contour lines
        labeled_levels = [ x for x in major_levels ]
        clabels = plt.clabel( CS1, labeled_levels, fmt='%.0f', fontsize=12 )
        for label in clabels:
            label.set_rotation(-90)

        CS2 = plt.contour( xi,yi,zi, levels=minor_levels, linewidths=1.0, colors='white', linestyles='dashed' )
        CS3 = plt.contourf(xi,yi,zi, 50,vmin=vmin,vmax=vmax,cmap=JCmap) # Fix to use correct radii
        plt.colorbar()
        #plt.contour(self.times/Decay.YR/10**6,self.radii[0:-1]/1000,np.transpose(data),15, colors='k')
        plt.xlabel('Time (Myr)')
        plt.ylabel('Radius (km)')
        plt.title(tit)
        return f
        
    def plotAttributeLine(self,att,tit,radius,unit=1):
        """
            Plots an attribute of a WOW model at a single position in the interior as it changes over time.
            A 1D Line plot.
            inputs:
             att -attribute to plot (String. Must be a non-dictionary attribute in the WOW.Planet class)
             tit - title of the plot (String)
             radius - The radius index at which to plot the attribute (number between 0 and nr)
             unit - A multiplier to adjust the values of the attribute
        """
        matplotlib.rcParams.update({'font.size': 22})
        data = np.zeros(self.nt)
        for j in range(self.nt):
            data[j]=getattr(self.grid[j][radius], att)
        f=plt.figure(figsize=(10,6))
        plt.plot(self.times/Decay.YR/10**6,data*unit,100) # Fix to use correct radii
        plt.xlabel('Time (Myr)')
        plt.ylabel(tit)
        #print(data)
        return f
    
    def plotDictAttribute(self,att,key,tit,unit=1):
        """
            Plots an attribute of a WOW model as it changes over time and radius. Makes a 2D, filled contour plot.
            For dictionary attributes.
            inputs:
             att - attribute to plot (String. Must be a dictionary attribute in the WOW.Planet class)
             key - the key of the dictionary that is wished to be plotted (String)
             tit - title of the plot (String)
             unit - A multiplier to adjust the values of the attribute
        """
        matplotlib.rcParams.update({'font.size': 22})
        data = np.zeros((self.nt,self.nr))
        for i in range(self.nr):
            for j in range(self.nt):
                tempItem=getattr(self.grid[j][i], att)
                if key in tempItem:
                    data[j][i]=tempItem[key]

        xi = np.zeros([self.nt, self.nr])
        yi = np.zeros([self.nt, self.nr])

        for i in range(0, self.nt):
            for j in range(0, self.nr):
                xi[i, j] = self.times[i] / Decay.YR / 10 ** 6
                yi[i, j] = self.grid[i, j].Top/1000

        # xi=self.times/Decay.YR/10**6
        # yi=self.radii[0:-1]/1000
        zi = np.transpose(data)
        xi = np.transpose(xi)
        yi = np.transpose(yi)


        f=plt.figure(figsize=(10,6))
        plt.contourf(xi,yi,zi*unit,20) # Fix to use correct radii
        plt.colorbar()
        plt.contour(xi,yi,zi*unit,15, colors='k')
        plt.xlabel('Time (Myr)')
        plt.ylabel('Radius (km)')
        plt.title(tit)
        return f
        
    def plotDictAttributeMassScaled(self,att,key,tit,vmin,vmax,unit=1):
        """
            Plots an attribute of a WOW model as it changes over time and radius. Makes a 2D, filled contour plot.
            Scales the result by the mass of the cell. Useful for looking at abundance fractions.
            For dictionary attributes.
            inputs:
             att - attribute to plot (String. Must be a dictionary attribute in the WOW.gridCell class)
             key - the key of the dictionary that is wished to be plotted (String)
             tit - title of the plot (String)
             vmin - minimum value to be plotted
             vmax - maximum value to be plotted
             unit - A multiplier to adjust the values of the attribute
        """
        matplotlib.rcParams.update({'font.size': 22})
        data = np.zeros((self.nt,self.nr))
        for i in range(self.nr):
            for j in range(self.nt):
                tempItem=getattr(self.grid[j][i], att)
                if key in tempItem:
                    data[j][i]=tempItem[key]/self.grid[j][i].Mass
        f=plt.figure(figsize=(10,6))
        plt.contourf(self.times/Decay.YR/10**6,self.radii[0:-1]/1000,np.transpose(data)*unit,20, vmin=vmin,vmax=vmax) # Fix to use correct radii
        plt.colorbar()
        plt.contour(self.times/Decay.YR/10**6,self.radii[0:-1]/1000,np.transpose(data)*unit,15, colors='k')
        plt.xlabel('Time (Myr)')
        plt.ylabel('Radius (km)')
        plt.title(tit)
        return f
    
    def plotDictAttributeLine(self,att,key,tit,radius,unit=1):
        """
            Plots an attribute of a WOW model at a single position in the interior as it changes over time.
            A 1D Line plot.
            For dictionary attributes.
            inputs:
             att - attribute to plot (String. Must be a dictionary attribute in the WOW.gridCell class)
             key - the key of the dictionary that is wished to be plotted (String)
             tit - title of the plot (String)
             radius - The radius index at which to plot the attribute (number between 0 and nr)
             unit - A multiplier to adjust the values of the attribute
        """
        matplotlib.rcParams.update({'font.size': 22})
        data = np.zeros(self.nt)
        for j in range(self.nt):
            tempItem=getattr(self.grid[j][radius], att)
            data[j]=0
            if key in tempItem:
                data[j]=tempItem[key]
        f=plt.figure(figsize=(10,6))
        plt.plot(self.times/Decay.YR/10**6,data*unit,100) # Fix to use correct radii
        plt.xlabel('Time (Myr)')
        plt.ylabel(tit)
        #print(data)
        return f,data

    def multiplotDictAttributeLine(self,att,keys,tit,radius,unit=1):
        """
            Plots multiple attributes within a dictionary attribute of a WOW model at a single position in the interior
            as they change over time.
            A 1D Line plot.
            For multiple keys in a dictionary attribute.
            inputs:
             att - attribute to plot (String. Must be a dictionary attribute in the WOW.gridCell class)
             key - the keys of the dictionary that are wished to be plotted (list of strings)
             tit - title of the plot (String)
             radius - The radius index at which to plot the attribute (number between 0 and nr)
             unit - A multiplier to adjust the values of the attribute
        """
        matplotlib.rcParams.update({'font.size': 22})
        f = plt.figure(figsize=(10, 6))
        for key in keys:
            data = np.zeros(self.nt)
            for j in range(self.nt):
                tempItem=getattr(self.grid[j][radius], att)
                data[j]=0
                if key in tempItem:
                    data[j]=tempItem[key]
            plt.plot(self.times/Decay.YR/10**6,data*unit,100,label=key) # Fix to use correct radii
        plt.xlabel('Time (Myr)')
        plt.ylabel(tit)
        plt.legend()
        #print(data)
        return f


    def plotSimplePhases(self,radius,minorPhases="test"):
        """
            Makes a stackplot/sandplot of the mineral phase assemblage at a given depth in the interior of a model.
            Lumps all minerals into 10 categories: hydrous silicates, anhydrous silicates, graphite, quartz, carbonates,
            iron/iron-oxides, sulfide, sulfates, Al-oxides, and other
            Inputs:
            radius - The radius index at which to plot the attribute (number between 0 and nr)
        """
        pP = dict()

        if minorPhases=="test":
            minorPhases= ["Bugoff"]

        lab_dict = {"IOM": "IOM",
                    "IOMp": "IOM pyrolysates",
                    "other": "minor phases",
                    "gph": "Graphite",
                    "q": "Quartz",
                    "Opx": "Anhydrous silicates",
                    "Cpx": "Anhydrous silicates",
                    "acm": "Anhydrous silicates",
                    "pyr": "Sulfides",
                    "Po": "Sulfides",
                    "tro": "Sulfides",
                    "lot": "Sulfides",
                    "trov": "Sulfides",
                    "Amph": "Hydrous silicates",
                    "Chl": "Hydrous silicates",
                    "Tlc": "Hydrous silicates",
                    "Pu": "Hydrous silicates",
                    "Do": "Carbonates",
                    "Cc": "Carbonates",
                    "cc": "Carbonates",
                    "dol": "Carbonates",
                    "arag": "Carbonates",
                    "Pl": "Anhydrous silicates",
                    "ab": "Anhydrous silicates",
                    "hem": "Hematite",
                    "gth": "Goethite",
                    "Ol": "Anhydrous silicates",
                    "Sp": "Magnetite",
                    "Atg": "Hydrous silicates",
                    "glt": "Hydrous silicates",
                    "cen": "Anhydrous silicates",
                    "ne": "Anhydrous silicates",
                    "pren": "Anhydrous silicates",
                    "en": "Anhydrous silicates",
                    "liz": "Hydrous silicates",
                    "any": "Sulfates",
                    "naph": "Hydrous silicates",
                    "cor": "Al Oxides",
                    "Mag": "Carbonates",
                    "Gt": "Al Oxides",
                    "iron": "Iron",
                    "mt": "Magnetite",
                    "hlt": "Chlorides", "syv": "Chlorides", "sdl": "Chlorides"}

        col_dict = {"IOM": "#964B00",
                    "IOM pyrolysates": "#5C4033",
                    "minor phases": 'skyblue',
                    "Graphite": "#000000",
                    "Quartz": "#FFFFFF",
                    "Carbonates": "#808080",
                    "Anhydrous silicates": "#9ab973",
                    "Sulfides": "#E1C16E",
                    "Hydrous silicates": "#033220",
                    "Hematite": "#b7410e",
                    "Goethite": "#3b3b3b",
                    "Magnetite": "#5C4033",
                    "Al Oxides": "#9A2A2A",
                    "Sulfates": "#b0c4de",
                    "Iron": "#A9A9A9"}

        for j in range(self.nt):
            phases = self.grid[j][radius].RockPhases
            for i in range(len(phases)):
                if "_rs" in phases[i]:
                    phases[i] = phases[i].replace('_rs', '')
                if "_1" in phases[i]:
                    phases[i] = phases[i].replace('_1', '')
            for i in range(0, len(phases)):
                if not phases[i] == "Bulk":
                    labT = "other"
                    if phases[i] not in minorPhases and phases[i] not in lab_dict:
                        print(phases[i])
                    if phases[i] in lab_dict:
                        labT = lab_dict[phases[i]]
                    if labT in pP:
                        pP[labT][j] += self.grid[j][radius].RockPhaseDat[i]["wt%"]
                    else:
                        pP[labT] = np.zeros(self.nt)
                        pP[labT][j] = self.grid[j][radius].RockPhaseDat[i]["wt%"]
            if "IOM" in self.grid[j][radius].RockComp:
                if "IOM" in pP:
                    pP["IOM"][j] += self.grid[j][radius].RockComp["IOM"] / self.grid[j][radius].Mass * 100
                else:
                    pP["IOM"] = np.zeros(self.nt)
                    pP["IOM"][j] = self.grid[j][radius].RockComp["IOM"] / self.grid[j][radius].Mass * 100
        sumM = np.zeros(self.nt)
        for j in range(self.nt):
            for i in pP:
                if not i == "IOM":
                    sumM[j] += pP[i][j]
        for j in range(self.nt):
            if "IOM" in pP:
                IOMp = pP["IOM"][j]
            else:
                IOMp = 0
            for i in pP:
                if not i == "IOM":
                    pP[i][j] = pP[i][j] / sumM[j] * (100 - IOMp)

        color_map = []
        for i in pP:
            if i in col_dict:
                color_map.append(col_dict[i])
            else:
                color_map.append(col_dict['minor phases'])

        f = plt.figure(figsize=(12, 6))
        plt.stackplot(self.times / Decay.YR / 10 ** 6, pP.values(), labels=pP.keys(), colors=color_map)
        plt.tight_layout(rect=[0, 0, 0.75, 1])
        plt.xlabel('Time (Myr)')
        plt.ylabel('Wt %')
        plt.title('Phase assemblage at %0.2f m deep' % (self.radii[-1] - self.radii[radius]))
        plt.tick_params(labelright=True, right=True)
        plt.ylim([0, 100])
        plt.legend(bbox_to_anchor=(1.6, 1.0), loc='upper right',
                   ncol=1, fancybox=True, shadow=True)
        return f

   
    def plotPhaseAssemblage(self,radius, minorPhases="test"):
        """
            Makes a stackplot/sandplot of the mineral phase assemblage at a given depth in the interior of a model.
            Inputs:
            radius - The radius index at which to plot the attribute (number between 0 and nr)
            minorPhases - list of minerals to be lumped together as one "minor phase" listing (list of strings)
        """
        pP=dict()
        
        if minorPhases=="test":
            minorPhases= ['F','Mica', 'Fsp', 'Sp', 'ky', 'Gt', 'trd', 'crst','Stlp','law','Pu','ank','Mica','Bio','Fsp','Sp']
        
        col_dict={"IOM":"#964B00",
                  "IOM pyrolysates":"#5C4033",
                  "minor phases":'skyblue',
                  "gph: graphite":"#000000",
                  "qtz: quartz":"#FFFFFF",
                  "cb: carbonates":"#808080",
                  "px: pyroxene":"#454B1B",
                  "py: pyrite":"#FFD700",
                  "po: pyrrhotite":"#E1C16E",
                  "amph: amphibole":"#033220",
                  "chl: chlorite":"#008080",
                  "tlc: talc":"#D3D3D3",
                  "pl: plagioclase":"#FF0000",
                  "hem: hematite":"#b7410e",
                  "gth: goethite":"#A9A9A9",
                  "mag: magnetite":"#5C4033",
                  "sp: spinel":"#E6E6FA",
                  "srp: serpentine":"#adb2a5",
                  "su: sulfates":"#b0c4de",
                  "phl: phlogopite":"#d53600",
                  "tro: troilite":"#C0C0C0",
                  "ol: olivine":"#9ab973",
                  "ens: enstatite":"#CC7722",
                  "cor: corundum":"#e0115f",
                  "Gt: garnet":"#9A2A2A",
                  "Iron":"#A9A9A9"}

        lab_dict={"IOM":"IOM",
                  "IOMp":"IOM pyrolysates",
                  "other":"minor phases",
                  "gph":"gph: graphite",
                  "q":"qtz: quartz",
                  "Opx":"px: pyroxene",
                  "Cpx":"px: pyroxene",
                  "acm":"px: pyroxene",
                  "pyr":"py: pyrite",
                  "Po":"po: pyrrhotite",
                  "tro":"tro: troilite",
                  "lot":"tro: troilite",
                  "trov":"po: pyrrhotite",
                  "Amph":"amph: amphibole",
                  "Chl":"chl: chlorite",
                  "Tlc":"tlc: talc",
                  "Do":"cb: carbonates",
                  "Cc":"cb: carbonates",
                  "cc": "cb: carbonates",
                  "dol":"cb: carbonates",
                  "arag":"cb: carbonates",
                  "Pl":"pl: plagioclase",
                  "ab":"pl: plagioclase",
                  "hem":"hem: hematite",
                  "gth": "gth: goethite",
                  "Ol":"ol: olivine",
                  "Sp":"sp: spinel",
                  "Atg":"srp: serpentine",
                  "glt":"srp: serpentine",
                  "cen":"ens: enstatite",
                  "pren": "ens: enstatite",
                  "en": "ens: enstatite",
                  "liz": "srp: serpentine",
                  "any":"su: sulfates",
                  "naph":"phl: phlogopite",
                  "cor":"cor: corundum",
                  "Mag":"cb: carbonates",
                  "Gt":"Gt: garnet",
                  "iron":"Iron",
                  "hlt":"hlt: halite", "syv":"syv: sylvite", "sdl":"sdl: sodalite"}


        for j in range(self.nt):
            phases=self.grid[j][radius].RockPhases
            for i in range(len(phases)):
                if "_rs" in phases[i]:
                    phases[i]=phases[i].replace('_rs','')
                if "_1" in phases[i]:
                    phases[i]=phases[i].replace('_1','')
            for i in range(0,len(phases)):
                if not phases[i]=="Bulk":
                    labT="other"
                    if phases[i] not in minorPhases and phases[i] not in lab_dict:
                        print(phases[i])
                    if phases[i] in lab_dict:
                        labT=lab_dict[phases[i]]
                    if labT in pP:
                        pP[labT][j]+=self.grid[j][radius].RockPhaseDat[i]["wt%"]
                    else:
                        pP[labT]=np.zeros(self.nt)
                        pP[labT][j]=self.grid[j][radius].RockPhaseDat[i]["wt%"]
            if "IOM" in self.grid[j][radius].RockComp:
                if "IOM" in pP: 
                    pP["IOM"][j]+=self.grid[j][radius].RockComp["IOM"]/self.grid[j][radius].Mass*100
                else:
                    pP["IOM"]=np.zeros(self.nt)
                    pP["IOM"][j]=self.grid[j][radius].RockComp["IOM"]/self.grid[j][radius].Mass*100
        sumM=np.zeros(self.nt)
        for j in range(self.nt):
            for i in pP:
                if not i=="IOM":
                    sumM[j]+=pP[i][j]
        for j in range(self.nt):
            if "IOM" in pP:
                IOMp=pP["IOM"][j]
            else:
                IOMp=0
            for i in pP:
                if not i=="IOM":
                    pP[i][j]=pP[i][j]/sumM[j]*(100-IOMp)

        color_map=[]
        for i in pP:
            if i in col_dict:
                color_map.append(col_dict[i])
            else:
                color_map.append(col_dict['minor phases'])
       

        f=plt.figure(figsize=(12,6))
        plt.stackplot(self.times/Decay.YR/10**6,pP.values(),labels=pP.keys(),colors = color_map)
        plt.tight_layout(rect=[0, 0, 0.75, 1])
        plt.xlabel('Time (Myr)')
        plt.ylabel('Wt %')
        plt.title('Phase assemblage at %0.2f m deep'%(self.radii[-1]-self.radii[radius]))
        plt.tick_params(labelright=True, right=True)
        plt.ylim([0,100])
        plt.legend(bbox_to_anchor=(1.6, 1.0), loc='upper right',
                   ncol=1, fancybox=True, shadow=True)
        return f



    def calc_press(self,time_index):
        """
            Calculates the pressure in the interior
        """
        self.Mass=self.calc_mass(time_index)
        M=self.Mass
        dP=0
        for i in range(self.nr-1,0,-1):
            G = 6.67*10**-11
            R = self.grid[time_index][i].Bot
            M = M-self.grid[time_index][i].Mass
            g = G*M/R**2
            dh = self.grid[time_index][i].Top-R
            dens=self.grid[time_index][i].Dens
            dP = dP+dens*g*dh
            self.grid[time_index][i].Press=dP
        self.grid[time_index][0].Press=dP

    def calc_mass(self,time_index):
        """
            sums mass of all cells
        """
        sumM=0
        for i in range(0,self.nr):
            sumM = sumM+self.grid[time_index][i].Mass
        return sumM



######### User helper functions


def add_element(comp, element, mass_fraction):
    """
        Add an element to a composition dictionary (values are mass fractions of the
        body, as passed to Planet.initialize_comp) without changing the total: the other
        entries are scaled down so the dictionary keeps the same sum.
            comp - dictionary {element: mass fraction}
            element - element to add (e.g. "Cl")
            mass_fraction - mass fraction of the body to assign to that element
    """
    total = sum(comp.values())
    if mass_fraction > total:
        raise ValueError(f"cannot put {mass_fraction} of the body's mass as {element} "
                         f"into a component holding only {total}")
    scale = (total - mass_fraction) / total
    for k in comp:
        comp[k] *= scale
    comp[element] = comp.get(element, 0.0) + mass_fraction
    return comp


def calcOriginAbundance(abund,el):
    """
        Calculates the original abundance of a radioactive isotope based on its current present-day abundance
        inputs:
        abund - mole fraction of radioisotope at present day
        el - name of element (string, one of the isotopes in decay.py)
    """
    return Decay.calcOriginAbund(abund,el)

def molMass2elMass(molDic):
    """
        Convert mole fraction to elemental mass fraction.
    """
    elDic={}
    for i in molDic:
        f = Formula(i)
        df = f.composition().dataframe()
        compDict=f.composition().dataframe().to_dict()["Fraction"]
        for j in compDict:
            if j in elDic:
                elDic[j]+=compDict[j]*molDic[i]
            else:
                elDic[j]=compDict[j]*molDic[i]
    return elDic


######### To be omitted
    
def callIceEquil(IceDict, waterDict, press, temp, T_melt=273.15):
    """
       Melt all of a cell's ice above 273.15 K: its contents are added to the cell's water
       and the melting heat of its H and O is returned (J). (Before, the ice's amounts
       replaced the water's, deleting any water and solutes already in the cell, and the
       heat was computed from the result.)
    """
    heat = 0
    IceMeltHeat=334*1000 #J/kg
    if temp>T_melt:
        if 'O' in IceDict and 'H' in IceDict:
            heat=(IceDict["O"]+IceDict["H"])*IceMeltHeat
            for i in IceDict:
                waterDict[i]=waterDict.get(i, 0.0)+IceDict[i]
                IceDict[i]=0
    return heat
        














