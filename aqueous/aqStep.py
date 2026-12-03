from eq36 import *
import numpy as np
import WOW
from diagnostics import MassBalanceError, InvalidStateError


def NO_AQ_RESULT():
    '''
        Result used when EQ3NR does not converge for a cell:
        pH, pH2, minerals, species, activities, gases, heat
    '''
    return np.array([]), 0, {}, {}, {}, {}, 1

class aqStep:
    '''
        Class to handle aqueous equilibration functions
    '''
    def callAqRockEquil(rockDict, waterDict, press, temp, WR, name, ind, M_Cl=None):
        '''
            Equilibrate a rock cell's pore water with its rock (see runEq36_rock). Returns
            species, activities, pH, pH2, gases, minerals, and the dissolved amount of each
            element at equilibrium (kg; None if there was no result).
        '''
        heat=0
        if not eq36_temperature_ok(temp, press):
            raise InvalidStateError(f"EQ3/6 called for cell {name}{ind} at {temp:.2f} K, "
                                    f"outside the database range at {press*1e-5:.1f} bar")
        if waterDict.get("H", 0)>0 and waterDict.get("O", 0)>0:
            innitEQfiles(name, str(ind))
            pH, pH2, precip, aqSpec, aqAct, aqGas, heat, dissolved = runEq36_rock(temp, press, waterDict, rockDict, WR, name, str(ind), M_Cl)
            return aqSpec, aqAct, pH, pH2, aqGas, precip, dissolved
        else:
            return {}, {}, 0, 0, {}, {}, None

    def callAqEquil(waterDict,press,temp,name,ind, M_Cl):
        '''
            Call EQ36 files without rock
        '''
        heat=0
        #ElstoAdd={}
        #elementList=["H","C","S","N","Mg","Si","Fe","Ca","Na","Al","K","O"]
        #for i in elementList:
        #    ElstoAdd[i]=0
        #    if i in waterDict:
        #        ElstoAdd[i]=waterDict[i]
        #        waterDict[i]=0
        waterDict = WOW.merge_leached(waterDict)
        # The caller chooses the temperature (eq36_run_temperature); it must be in range
        if not eq36_temperature_ok(temp, press):
            raise InvalidStateError(f"EQ3/6 called for cell {name}{ind} at {temp:.2f} K, "
                                    f"outside the database range at {press*1e-5:.1f} bar")
        innitEQfiles(name,str(ind))
        pH, pH2, precip, aqSpec, aqAct, aqGas, heat = runEq36(temp,press,waterDict,name,str(ind),M_Cl)
        return pH, pH2, precip, aqSpec, aqAct, aqGas, heat

    def inv_refactor_water(dict):
        '''
            Change H2O to H and O weight
        '''
        mH2O=dict["H2O"]
        if "H" in dict:
            dict["H"] += 1 / 9 * mH2O
        else:
            dict["H"] = 1 / 9 * mH2O
        if "O" in dict:
            dict["O"] += 8 / 9 * mH2O
        else:
            dict["O"] = 8 / 9 * mH2O
        del dict['H2O']
        return dict

    def refactor_water(AqComp):
        '''
            Change H and O into H2O mass
            TODO overly complicated. Need to simplify
        '''

        sumM=0
        for i in AqComp:
            sumM+=AqComp[i]

        AqCompNew={}

        if "H" not in AqComp:
            AqCompNew["H"]=0
        if "O" not in AqComp:
            AqCompNew["O"]=0
        for i in AqComp:
            AqCompNew[i]=AqComp[i]
        mFH=2/18
        mFO=16/18
        if AqCompNew["H"]>mFH*(AqCompNew["H"]+AqCompNew["O"]):
            mH = mFH*(AqCompNew["H"]+AqCompNew["O"])
            AqCompNew["H"] = AqCompNew["H"]-mH
            mO = AqCompNew["O"]
            AqCompNew["O"]=0
            if "H2O" in AqCompNew:
                AqCompNew["H2O"]=AqCompNew["H2O"]+mO+mH
            else:
                AqCompNew["H2O"] = mO + mH
        else:
            mO = mFO*(AqCompNew["H"]+AqCompNew["O"])
            AqCompNew["O"] = AqCompNew["O"]-mO
            mH = AqCompNew["H"]
            AqCompNew["H"]=0
            if "H2O" in AqCompNew:
                AqCompNew["H2O"]=AqCompNew["H2O"]+mO+mH
            else:
                AqCompNew["H2O"] = mO + mH

        sumM2 = 0
        for i in AqCompNew:
            sumM2 += AqCompNew[i]

        if abs(sumM2-sumM)>100000:
            raise MassBalanceError(
                f"refactor_water changed fluid mass from {sumM:.6g} to {sumM2:.6g} kg; "
                f"before: {AqComp}, after: {AqCompNew}")

        return AqCompNew

    def simple_freeze(AqComp, IceCompNew, temp):
        '''
            Freeze water into ice
        '''
        heat=0
        frozen=False
        IceMeltHeat = 334 * 1000  # J/kg
        if temp<calcFreezePoint(AqComp):
            frozen=True
            heat = AqComp["H2O"] * IceMeltHeat
        return heat, frozen, IceCompNew

    # implement Frezchem
    def freeze_complex(cell,AqComp,AqOriginal,IceComp,press,temp,name,ind):
        '''
            Freeze water into ice
        '''
        AqCompNew={}
        frozen=False
        partial=False
        heat = 0
        fp=calcFreezePoint(AqComp)
        newTemp=temp
        if temp<fp:
            dT=fp-temp
            newTemp=fp
            dE=dT*cell.Cp*cell.Mass
            IceMeltHeat = 334 * 1000  # J/kg

            mH2O_frozen=dE/IceMeltHeat

            if AqComp["H2O"]>mH2O_frozen:
                AqCompNew = AqOriginal
                AqCompNew["H"]=AqCompNew["H"]-1/9*mH2O_frozen
                AqCompNew["O"] = AqCompNew["O"] - 8 / 9 * mH2O_frozen
                if "H" in IceComp:
                    IceComp["H"] += 1/9*mH2O_frozen
                else:
                    IceComp["H"] = 1/9*mH2O_frozen
                if "O" in IceComp:
                    IceComp["O"] += 8/9*mH2O_frozen
                else:
                    IceComp["O"] = 8/9*mH2O_frozen
                partial=True
            else:
                # All of the water freezes: its H and O become ice and everything else
                # (solutes, leached or native) is rejected as impurities, which the Planet
                # adds to the ocean below. (Previously the solutes' mass was also added to
                # the ice as H2O and balanced by negative H and O among the impurities.)
                frozen=True
                for el in ("H", "O"):
                    IceComp[el] = IceComp.get(el, 0.0) + AqOriginal.get(el, 0.0)
                AqCompNew = {el: m for el, m in AqOriginal.items() if el not in ("H", "O") and m != 0}
                heat = (AqOriginal.get("H", 0.0) + AqOriginal.get("O", 0.0)) * IceMeltHeat

        return heat, frozen, partial, IceComp, AqCompNew, newTemp



    def freeze(AqComp,AqOriginal,press,temp,name,ind):
        '''
            Obsolete
        '''
        IceComp={}
        AqCompNew={}
        frozen=False
        heat = 0
        if temp<calcFreezePoint(AqComp):
            frozen=True
            IceComp["H2O"]=AqComp["H2O"]
            testAdd=0
            for i in AqComp:
                if not i=="H2O":
                    IceComp["H2O"]+=AqComp[i]
                    testAdd+=AqComp[i]
                    AqCompNew[i]=AqComp[i]
            #print("H then O")
            #print(1/9*testAdd)
            #print(8/9*testAdd)
            IceMeltHeat = 334 * 1000  # J/kg
            heat = IceComp["H2O"] * IceMeltHeat
            if "H2O" in IceComp:
                IceComp = aqStep.inv_refactor_water(IceComp)
            if "H2O" in AqCompNew:
                AqCompNew = aqStep.inv_refactor_water(AqCompNew)

            AqCompNew["H"]=-(IceComp["H"]-AqOriginal['H'])
            AqCompNew["O"]=-(IceComp["O"]-AqOriginal['O'])

        return heat, frozen, IceComp, AqCompNew


def calcFreezePoint(AqComp):
    '''
        Rough approximation of freezing point based on solute concentration
    '''
    mols=convert_WttoMol(AqComp)
    tot=0
    for i in mols:
        if not i=="H2O":
            tot+=mols[i]
    Kf=1.86
    dT=tot*Kf
    fT=273.15-dT
    return fT


def innitEQfiles(modelName,r):
    '''
        Initialize EQ36 files
    '''
    copyMasters(modelName,r)



# Check weight units of input-output
# Correct input of Cl and pH2
# Water mixing
# redundant water mass? In dictionary and mWater? 

# Need to extract heat if its worth it
def runEq6(Temperature,Pressure,reacs,name,ind):
    '''
        Obsolete
    '''
    ni=name+str(ind)
    ST=Temperature
    w=convert_WttoMol(reacs)
    updateSpecialReactant(w,ni)
    #updateReacts(reacs,name+str(ind)) # DELETE
    executeEQ6(Temperature,Pressure,name,str(ind))
    N,Xi = numberOfSteps(ni)
    minerals = extractProduct(N,ni)
    Aqs,Acts = extractAq(N,ni)
    Fugs = extractFug(N,ni)
    endAq = extractEnd(Aqs)
    endActs = extractEnd(Acts)
    endMin = extractEnd(minerals)
    endFugs=extractEnd(Fugs)
    pH =extractpH(ni)
    pH2=extractpH2(Fugs)
    heat=1
    return pH, pH2, endMin, endAq, endActs, endFugs, heat

def extractpH2(dic):
    '''
        Extract pH2 from EQ36 output
    '''
    if 'H2(aq)' in dic:
    	return -np.log10(dic['H2(aq)'])
    return 0

def chloride_molality(water):
    '''
        Cl- molality (mol per kg H2O) of a water composition that has an "H2O" entry
        (see aqStep.refactor_water)
    '''
    h2o = water.get("H2O", 0.0)
    if h2o <= 0:
        return 0.0
    return water.get("Cl", 0.0) / 0.035453 / h2o


# Trace NH3(aq) put in every EQ3NR starting solution (mol per kg of solvent). Without a
# redox couple in the starting solution EQ6 cannot add a reducing reactant: its first step
# fails with "critical redox instability" and the run stays at the unreacted start. The
# seed only stabilizes the calculation (results do not depend on its size); its N and H
# are taken from the EQ6 reactant, so the system's composition is unchanged.
REDOX_SEED_MOLAL = 1e-6


def seed_redox(moles, ni):
    '''
        Move up to REDOX_SEED_MOLAL of N (with 3 H each) from the EQ6 reactant `moles`
        (mol per kg of solvent; modified in place) into the EQ3NR starting solution as
        NH3(aq). The H comes from the reactant; if it has too little (water whose H is all
        in H2O), the rest comes from the solvent water, and the O that water held goes into
        the reactant (1.5 O per 3 H). Every element is conserved; the solvent's 1 kg is
        short by at most 1.5e-6 mol of H2O (27 micrograms). (Before, a reactant without free
        H got no seed, and EQ6 failed with "critical redox instability": 4,100 ocean
        cell-steps in the Demo with its water starting as ice.)
    '''
    n = min(REDOX_SEED_MOLAL, moles.get("N", 0.0))
    if n > 0:
        h_reactant = min(3 * n, max(moles.get("H", 0.0), 0.0))
        moles["N"] -= n
        if h_reactant > 0:
            moles["H"] -= h_reactant
        h_water = 3 * n - h_reactant
        if h_water > 0:
            moles["O"] = moles.get("O", 0.0) + h_water / 2
        setBasisMolality("NH3(aq)", n, ni)
    return n


def runEq36(Temperature,Pressure,water,name,ind,M_Cl=None):
    '''
        Run EQ36 files (M_Cl is ignored: Cl- comes from the water composition)
    '''
    ni=name+str(ind)
    mH2  = 0.0000000000 #10**-pH2
    mCl  = chloride_molality(water)
    ST=Temperature
    
    w=convert_WttoMol(water)

    updateAQ(mH2,mCl,name+str(ind))
    seed_redox(w, ni)
    updateSpecialReactant(w,ni)
    
    if not runModel(Temperature,Pressure,name,str(ind)):
        return NO_AQ_RESULT()
    N,Xi = numberOfSteps(ni)
    minerals = extractProduct(N,ni)
    Aqs,Acts = extractAq(N,ni)
    Fugs = extractFug(N,ni)
    endAq = extractEnd(Aqs)
    endActs = extractEnd(Acts)
    endMin = extractEnd(minerals)
    endFugs=extractEnd(Fugs)
    pH =extractpH(ni)
    pH2 =extractpH2(Fugs)
    heat=1

    for i in endMin:
        endMin[i]=(10**endMin[i])/55.55
 
    return pH, pH2, endMin, endAq, endActs, endFugs, heat


# Molar masses (g/mol) of the elements EQ3/6 can take as reactant or solute
MOLAR_MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "Na": 22.990, "Mg": 24.305,
              "Al": 26.982, "Si": 28.086, "S": 32.06, "Cl": 35.453, "K": 39.098, "Ca": 40.078,
              "Fe": 55.845}


# EQ3NR basis species that carry each dissolved element of the starting solution
BASIS_SPECIES = {"C": "HCO3-", "N": "NH3(aq)", "S": "HS-", "Na": "Na+", "K": "K+", "Mg": "Mg++",
                 "Ca": "Ca++", "Fe": "Fe++", "Al": "Al+++", "Si": "SiO2(aq)", "Cl": "Cl-"}


def eq36_temperature_ok(tempK, pressPa):
    '''
        True if the temperature is within the range of the EQ3/6 database used at this pressure
    '''
    lo, hi = temperature_limits(pressPa * 1e-5)
    return lo <= tempK - 273.15 <= hi


def eq36_run_temperature(tempK, pressPa):
    '''
        Temperature (K) to run EQ3/6 at for water at tempK, and how it was chosen:
          (tempK, "ok")      within the range of the database used at this pressure
          (limit, "clamped") below its lower limit but not below WOW.eq36_min_temperature:
                             run at the lower limit (extrapolation)
          (None, "cold")     below WOW.eq36_min_temperature: no calculation
          (None, "hot")      above its upper limit: no calculation
    '''
    lo, hi = temperature_limits(pressPa * 1e-5)
    T_C = tempK - 273.15
    if T_C > hi:
        return None, "hot"
    if T_C >= lo:
        return tempK, "ok"
    if tempK >= WOW.eq36_min_temperature:
        return lo + 273.15 + 1e-9, "clamped"   # (+1e-9: stays in range after rounding)
    return None, "cold"


def runEq36_rock(Temperature, Pressure, water, rock, WR, name, ind, M_Cl=None):
    '''
        Equilibrate a cell's pore water with its rock using EQ3/6. EQ3NR starts from a
        neutral chloride brine (the water's and reacting rock's Cl- balanced by Na+, then K+);
        EQ6 then reacts in everything else: the rest of the dissolved load and the rock.
            water - pore water composition (kg of each element; "<el>_lch" keys are the
                    part leached from the rock, see gridCell.leach)
            rock - composition of the rock that can react (kg of each element; inert phases
                   such as graphite already removed)
            WR - water:rock mass ratio: the pore water is in equilibrium with 1/WR kg per kg of
                 water of the cell's rock plus dissolved inventory (all of it if the cell has less)
        Returns pH, pH2, minerals, species, activities, gases, heat, and the amount of each
        element dissolved at equilibrium for this cell (kg, H and O excluded), or None if
        EQ3NR did not converge.
    '''
    ni = name + str(ind)
    mH2 = 0.0000000000

    refacted_w = aqStep.refactor_water(water)
    Wmass = refacted_w["H2O"]                      # kg of solvent water in the cell
    rock = {i: v for i, v in rock.items() if i not in WOW.rock_bound_elements and v > 0}
    rock_total = sum(rock.values())
    reacting = min(Wmass / WR, rock_total) if WR > 0 else rock_total
    frac = reacting / rock_total if rock_total > 0 else 0.0

    # Everything to equilibrate, mol per kg of solvent: the water's native dissolved load in
    # full, plus the share `frac` of the rock-derived inventory (rock + what the water has
    # leached before). Repeating the calculation with nothing changed gives the same result,
    # so leaching does not depend on how often EQ3/6 runs.
    total = {}
    for k, m in refacted_w.items():
        if k == "H2O" or m <= 0:
            continue
        e = WOW.base_element(k)
        share = frac if WOW.is_leached(k) else 1.0
        total[e] = total.get(e, 0.0) + share * m / (MOLAR_MASS[e] / 1000) / Wmass
    for e, m in rock.items():
        total[e] = total.get(e, 0.0) + frac * m / (MOLAR_MASS[e] / 1000) / Wmass
    # Starting solution (EQ3NR): all chloride, balanced by Na+ then K+ (H+ only for the rest)
    mCl = total.pop("Cl", 0.0)
    mNa = min(total.get("Na", 0.0), mCl)
    mK = min(total.get("K", 0.0), mCl - mNa)
    total["Na"] = total.get("Na", 0.0) - mNa
    total["K"] = total.get("K", 0.0) - mK
    # Reactant (EQ6): everything else
    moles = {e: n for e, n in total.items() if n > 0}

    updateAQ(mH2, mCl, name + str(ind))
    setBasisMolality("Na+", max(mNa, 1e-19), ni)
    setBasisMolality("K+", max(mK, 1e-19), ni)
    seed_redox(moles, ni)
    updateSpecialReactant(moles, ni)
    if not runModel(Temperature, Pressure, name, str(ind)):
        return NO_AQ_RESULT() + (None,)
    N, Xi = numberOfSteps(ni)
    minerals = extractProduct(N, ni)
    Aqs, Acts = extractAq(N, ni)
    Fugs = extractFug(N, ni)
    endAq = extractEnd(Aqs)
    endActs = extractEnd(Acts)
    endMin = extractEnd(minerals)
    endFugs = extractEnd(Fugs)
    pH = extractpH(ni)
    pH2 = extractpH2(Fugs)
    heat = 1

    for i in endMin:
        endMin[i] = (10 ** endMin[i]) / 55.55

    # dissolved amount of each element at equilibrium, for this cell's water (kg)
    molal, solvent = extractElements(ni)
    dissolved = {e: molal.get(e, 0.0) * solvent * Wmass * MOLAR_MASS[e] / 1000
                 for e in MOLAR_MASS if e not in ("H", "O")}

    return pH, pH2, endMin, endAq, endActs, endFugs, heat, dissolved

def convert_WttoMol(w):
    '''
        Convert wt. % to molality
    '''
    w = WOW.merge_leached(w)
    #Masses={"H":1,"C":12,"S":32,"N":28,"Mg":24.3,"Si":28.1,"Fe":55.8,"Ca":48.1,"Na":23,"Al":27,"K":39.1,"O":16,"H2O":18}
    Masses={"H":1,"C":12.01,"Mg":24.31,"Si":28.09,"Fe":55.85,"Ca":40.08,"Na":22.99,"Al":26.98,"K":39.10,"O":16,"S":32.07,"N":14.01,"Cl":35.45, "H2O":18}
    newW={}
    sumM=0
    for i in w:
        sumM+=w[i]
    for i in w:
        newW[i]=(w[i]/sumM)/(Masses[i]/1000) # Check!
    return newW      # yeah, this is wrong. Check molarity vs molality

def convert_norm_wt_to_Mol(w):
    '''
        Convert normalized wt. % to molality
    '''
    #Masses={"H":1,"C":12,"S":32,"N":28,"Mg":24.3,"Si":28.1,"Fe":55.8,"Ca":48.1,"Na":23,"Al":27,"K":39.1,"O":16,"H2O":18}
    Masses={"H":1,"C":12.01,"Mg":24.31,"Si":28.09,"Fe":55.85,"Ca":40.08,"Na":22.99,"Al":26.98,"K":39.10,"O":16,"S":32.07,"N":14.01}
    newW={}
    for i in w:
        if i in Masses:
            newW[i]=w[i]/Masses[i]*55.55 #(w[i]/sumM)/(/1000) # Check!
    return newW      # yeah, this is wrong. Check molarity vs molality
