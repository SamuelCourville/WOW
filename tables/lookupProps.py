import csv
import numpy as np

import WOW
from diagnostics import warn

##### UPDATE THIS LINE
main_dir=WOW.main_directory

# Other paths
lookup_dir=main_dir+"tables/perplex_lookup.csv"
k_dir=main_dir+"tables/k.csv"
cp_dir=main_dir+"tables/Cp.csv"
rho_dir=main_dir+"tables/rho.csv"


class LookupProps:
    """
        Class to contain functions related to grabbing data from thermal and physical property tables.
    """
    def loadk():
        """
            Load file with thermal conductivity values
        """
        coDict=LookupProps.read_Ncol_csv_to_dict(k_dir)
        return coDict
    def loadrho():
        """
            Load file with density values
        """
        coDict = LookupProps.read_Ncol_csv_to_dict(rho_dir)
        return coDict
    def loadcp():
        """
            load file with heat capacity values
        """
        coDict = LookupProps.read_Ncol_csv_to_dict(cp_dir)
        return coDict
    def loadperp():
        """
            Load file with cross references between Perple_X minerals and materials in other property tables
        """
        cross_dict = LookupProps.read_2col_csv_to_dict(lookup_dir)
        return cross_dict

    # ------------------------------------------------------------------
    # Cell properties. A cell is rock + pore water (AqComp) + ice. Each part is
    # weighted by its mass fraction in the cell, so the weights sum to 1.
    # The rock's properties come from Perple_X's solid phases only: the fluid Perple_X
    # predicts has been moved to the pore water, so it must not be counted with the rock.
    # Before Perple_X has run (no phases), the rock uses the table entry "undiff".
    # ------------------------------------------------------------------
    def organicFraction(rockComp):
        """
            Mass fraction of the rock that is organic matter
        """
        r = sum(rockComp.values())
        if r <= 0:
            return 0.0
        return sum(v for k, v in rockComp.items() if WOW.is_organic(k)) / r

    def massFractions(IceComp, AqComp, rockComp):
        """
            Mass fractions (rock, water, ice) of a cell
        """
        r = sum(rockComp.values())
        w = sum(AqComp.values())
        i = sum(IceComp.values())
        tot = r + w + i
        if tot <= 0:
            return 1.0, 0.0, 0.0
        return r / tot, w / tot, i / tot

    def solidPhases(RockPhases, RockPhaseDat):
        """
            (name, data) of the solid Perple_X phases: all except Bulk_rs and fluid (F) phases
        """
        out = []
        for name, d in zip(RockPhases, RockPhaseDat):
            base = name[:-3] if name.endswith("_rs") else name
            if name == "Bulk_rs" or base.split("_")[0] == "F":
                continue
            out.append((name, d))
        return out

    def rockHeatCap(cptab, crosstab, P, T, RockPhases, RockPhaseDat):
        """
            Specific heat capacity of the rock (solids only), J/kg/K: the solid phases'
            molar heat capacities Cp(J/K) / molar mass N(g), weighted by their mass
            fractions. (Applied to all phases, this reproduces MEEMUM's whole-system
            "Heat Capacity (J/K/kg)". MEEMUM 6.9.0's own "Solid Heat Capacity" line is not
            used: it gives implausible values, e.g. 5,600 J/kg/K at 600 C.)
        """
        solids = LookupProps.solidPhases(RockPhases, RockPhaseDat)
        tot = 0.0
        cp = 0.0
        for _, d in solids:
            c, n = d.get('Cp(J/K)', float("nan")), d.get('N(g)', float("nan"))
            if not (c == c and n == n and n > 0):
                tot = 0.0
                break
            tot += d['wt%']
            cp += d['wt%'] * c / n * 1000.0
        if tot > 0:
            return cp / tot
        names = list(RockPhases)
        if "Bulk_rs" in names:
            warn("no_solid_cp", "solid phases lack Cp or molar mass; using Perple_X's whole-system heat capacity")
            return RockPhaseDat[names.index("Bulk_rs")]["Heat Capacity (J/K/kg)"]
        key = LookupProps.crossRef('undiff_rs', crosstab)
        return LookupProps.HeatCapFunc(LookupProps.getCpCoeffs(key, cptab), P, T)

    def rockThermalCond(ktab, crosstab, P, T, RockPhases, RockPhaseDat):
        """
            Thermal conductivity of the rock: solid phases weighted by their mass fractions
        """
        solids = LookupProps.solidPhases(RockPhases, RockPhaseDat)
        tot = sum(d['wt%'] for _, d in solids)
        if not solids or tot <= 0:
            key = LookupProps.crossRef('undiff_rs', crosstab)
            return LookupProps.TCondFunc(LookupProps.getTcondCoeffs(key, ktab), P, T)
        k = 0.0
        for name, d in solids:
            C = LookupProps.getTcondCoeffs(LookupProps.crossRef(name, crosstab), ktab)
            k += d['wt%'] / tot * LookupProps.TCondFunc(C, P, T)
        return k

    def getRockDens(rhotab, crosstab, P,T,RockPhases,RockPhaseDat,M=None,rockComp=None):
        """
            Density of the rock: harmonic mean of the solid phase densities by mass fraction
        """
        solids = LookupProps.solidPhases(RockPhases, RockPhaseDat)
        tot = sum(d['wt%'] for _, d in solids)
        if not solids or tot <= 0:
            key = LookupProps.crossRef('undiff_rs', crosstab)
            return LookupProps.rhoFunc(LookupProps.getRhoCoeffs(key, rhotab), P, T)
        vol = 0.0
        for _, d in solids:
            vol += d['wt%'] / tot / d['Density(kg/m3)']
        return 1.0 / vol

    def calcHeatCap(cptab,crosstab,P,T,RockPhases,RockPhaseDat,IceComp,AqComp,M,rockComp):
        """
            Specific heat capacity of the cell (J/kg/K): mass-weighted mean of rock, water, ice
        """
        fr, fw, fi = LookupProps.massFractions(IceComp, AqComp, rockComp)
        fo = fr * LookupProps.organicFraction(rockComp)
        cp = (fr - fo) * LookupProps.rockHeatCap(cptab, crosstab, P, T, RockPhases, RockPhaseDat)
        cp += fo * WOW.organic_properties["heat_capacity"]
        if fw > 0:  # assumes the pore fluid is pure water
            cp += fw * LookupProps.HeatCapFunc(LookupProps.getCpCoeffs("Liquid water", cptab), P, T)
        if fi > 0:  # "H2O" in Cp.csv is water ice
            cp += fi * LookupProps.HeatCapFunc(LookupProps.getCpCoeffs("H2O", cptab), P, T)
        return cp

    def calcThermalCond(ktab,crosstab,P,T,RockPhases,RockPhaseDat,IceComp,AqComp,M,rockComp):
        """
            Thermal conductivity of the cell (W/m/K): mass-weighted arithmetic mean of rock,
            water and ice (an upper bound; see KNOWN_ISSUES.md)
        """
        fr, fw, fi = LookupProps.massFractions(IceComp, AqComp, rockComp)
        fo = fr * LookupProps.organicFraction(rockComp)
        k = (fr - fo) * LookupProps.rockThermalCond(ktab, crosstab, P, T, RockPhases, RockPhaseDat)
        k += fo * WOW.organic_properties["conductivity"]
        if fw > 0:  # assumes the pore fluid is pure water
            k += fw * LookupProps.TCondFunc(LookupProps.getTcondCoeffs("Liquid water", ktab), P, T)
        if fi > 0:
            k += fi * LookupProps.TCondFunc(LookupProps.getTcondCoeffs("Ice", ktab), P, T)
        return k

    def calcDens(rhotab, crosstab, P,T,RockPhases,RockPhaseDat,IceComp,AqComp,M,rockComp):
        """
            Density of the cell (kg/m3): volumes of rock, water and ice add
        """
        fr, fw, fi = LookupProps.massFractions(IceComp, AqComp, rockComp)
        vol = 0.0
        fo = fr * LookupProps.organicFraction(rockComp)
        if fr - fo > 0:
            vol += (fr - fo) / LookupProps.getRockDens(rhotab, crosstab, P, T, RockPhases, RockPhaseDat)
        if fo > 0:
            vol += fo / WOW.organic_properties["density"]
        if fw > 0:  # assumes the pore fluid is pure water
            vol += fw / LookupProps.rhoFunc(LookupProps.getRhoCoeffs("Liquid water", rhotab), P, T)
        if fi > 0:  # "H2O" in rho.csv is water ice
            vol += fi / LookupProps.rhoFunc(LookupProps.getRhoCoeffs("H2O", rhotab), P, T)
        return 1.0 / vol


    def HeatCapFunc(C, P, T):
        """
            Function to calculate heat capacity from coefficients
        """
        val = C[0]+C[1]*T+C[2]*T**2+C[3]*T**3+C[4]*T**-2
        return val

    def TCondFunc(C, P, T):
        """
            Calculate thermal conductivity from table coefficients and P,T
        """
        val = C[0]+C[1]/T+C[2]*T
        return val

    def rhoFunc(C, P, T):
        """
            Calculate thermal conductivity from table coefficients and P,T
        """
        val = C[0]
        return val



    
    def avgProps(vals,wts):
        """
            Weighted average of property values
        """
        avgVal=0
        for i in range(0,len(vals)):
            avgVal=avgVal+wts[i]*vals[i]
        return avgVal

    def crossRef(spec,cross_dict):
        """
            Cross reference perple_x minerals with other table entities.
        """
        spec = spec[:-3] # removes '_rs' from perplex name
        if spec in cross_dict:
            key = cross_dict[spec]
        else:
            warn("unknown_mineral:"+spec, "mineral "+spec+" is not in tables/perplex_lookup.csv; using silicate (olivine) properties")
            key = "Sillicates"
        return key

    def getTcondCoeffs(key,coDict):
        """
            Get k coefficients for specific material
        """
        return coDict[key]

    def getCpCoeffs(key,coDict):
        """
            Get Cp coefficients for specific material
        """
        return coDict[key]

    def getRhoCoeffs(key,coDict):
        """
            Get density coefficients for specific material
        """
        return coDict[key]

    def read_2col_csv_to_dict(file_path):
        """
            Read property csv file into dictionary
        """
        result_dict = {}
        with open(file_path, 'r') as file:
            csv_reader = csv.reader(file)
            for row in csv_reader:
                if len(row) == 2:
                    key, value = row
                    result_dict[key] = value
        return result_dict

    def read_Ncol_csv_to_dict(file_path):
        """
            read property csv file into dictionary
        """
        result_dict = {}
        first_row = True  # Flag to track the first row
        with open(file_path, 'r') as file:
            csv_reader = csv.reader(file)
            for row in csv_reader:
                if first_row:
                    first_row = False  # Skip the first row
                    continue
                if row:  # Ensure the row is not empty
                    key = row[0]
                    values = [float(i) for i in row[1:]]
                    result_dict[key] = values    
        return result_dict


