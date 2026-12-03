import numpy as np
from scipy.special import erf

import WOW
import perplex
from diagnostics import ExternalToolError, InvalidStateError, MassBalanceError, warn

# MEEMUM errors caused by the setup (files, paths, versions), not by the P-T-X point
_PERPLEX_SETUP_ERRORS = {"008", "010", "120", "191"}


def organicBreakdown(comp, org, p, t, prevOrgT):
    '''
        This function will handle the temperature driven breakdown of insoluble organic matter.
        Not complete yet
    '''
    if t<prevOrgT:
        return comp, org, {}, prevOrgT

    factSam=0.474
    # These functions come from my previous pluto work. Interpolated from Okumura 2011. Need to be upgraded
    CO2rel = 0.0102/factSam*(erf((t-680)/240)+1)-0.0102/factSam*(erf((prevOrgT-680)/240)+1)
    H2Orel = 0.004/factSam*(erf((t-620)/210)+1)-0.004/factSam*(erf((prevOrgT-620)/210)+1)
    CH4rel = 0.0015/factSam*(erf((t-860)/110)+1)-0.0015/factSam*(erf((prevOrgT-860)/110)+1)

    Ofrac = (32.0/44.0*CO2rel+16.0/18.0*H2Orel)
    Hfrac = (2.0/18.0*H2Orel+4.0/16.0*CH4rel)
    Cfrac = (12.0/44.0*CO2rel+12.0/16.0*CH4rel)

    Mtot=Ofrac+Hfrac+Cfrac

    Norg = org*(1-Mtot) # STILL NOT RIGHT. NEEDS TO BE FRACTION OF ORIGINAL MASS

    OfracRem = Ofrac*org
    CfracRem = Cfrac*org
    HfracRem = Hfrac*org

    comp["C"]=comp["C"]#+CfracRem
    comp["H"]=comp["H"]#+HfracRem
    comp["O"]=comp["O"]#+OfracRem


    #Norg={}
    oO=1 # Needs to be something else
    #Norg["O"]=org["O"]-Ofrac # WRONG!
    #Norg["H"]=org["H"]-Hfrac
    #Norg["C"]=org["C"]-Cfrac #*oO
    #print(t)
    #print(prevOrgT)
    #print(oO)
    #print(Ofrac)

    #volatiles={"CO2":CO2rel*oO,"H2O":H2Orel*oO,"CH4":CH4rel*oO}
    volatiles={"C":CfracRem,"H":HfracRem,"O":OfracRem}
    
    newOrgT=t

    return comp, Norg, volatiles, newOrgT


def bulk_enthalpy_cp(rows, names):
    '''
        Enthalpy (J/kg) and heat capacity (J/K/kg) of the whole equilibrium assemblage,
        fluid included, from a parsed MEEMUM result (None, None if absent)
    '''
    if "Bulk_rs" not in names:
        return None, None
    b = rows[list(names).index("Bulk_rs")]
    return b.get("Enthalpy (J/kg)"), b.get("Heat Capacity (J/K/kg)")


def rockEquil(Comp,AqComp,P,T,prevOrgT,T_prev=None):
    '''
        Executes Perple_X (MEEMUM) on grid cell's composition. Safe to call from
        several threads.
        T_prev: temperature (K) of the cell's previous equilibration. If given, the
        reaction heat since then is computed (see below).
        Returns composition, phase data, phase names, solid enthalpy, organic temperature,
        volatiles, success, the reaction heat per kg of the equilibrated system (J/kg,
        positive = endothermic; None if not computed) and that system's mass (kg).

        Reaction heat: the same composition is also equilibrated at T_prev, and
            q = [h(T) - h(T_prev)] - (c(T_prev) + c(T)) / 2 * (T - T_prev),
        with h and c the enthalpy and heat capacity of the whole assemblage, fluid
        included (Perple_X's aggregate heat capacity is that of the assemblage with fixed
        phase amounts). q is the enthalpy of the reactions between the two temperatures:
        the sensible heat, already paid through the cell's Cp, is removed, and the released
        or bound water's enthalpy is included. Using one composition at both temperatures
        keeps water moved in or out and leaching out of q.
    '''
    if "IOM" in Comp:
        org = Comp["IOM"]
    else:
        org=0


    Pc = P/100000/1000 #convert from pascals to kbar

    diffComp = {} # composition minus IOM
    sumComp = 0
    for key in Comp:    
        if key not in WOW.rock_bound_elements:  # IOM, U, Th: not sent to Perple_X
            diffComp[key]=Comp[key]
            sumComp += Comp[key]
    for key in AqComp:
        if WOW.is_dissolved_only(key):  # stays in the pore water
            continue
        diffComp[key] = diffComp.get(key, 0) + AqComp[key]
        sumComp += AqComp[key]

    orgFrac=org/(sumComp+org)
    if sumComp==0:
        raise InvalidStateError(
            f"rockEquil called with no rock or fluid mass (IOM={org}); rock composition: {Comp}")
    for key in diffComp:    
        diffComp[key] *= 100/sumComp
        if diffComp[key]<0: # This should never be negative. But sometimes it is. Why?
            raise MassBalanceError(
                f"negative mass of {key} ({diffComp[key]:.4g} wt%) sent to Perple_X at "
                f"T={T:.1f} K, P={P:.4g} Pa; composition (wt%): {diffComp}")



    ddicts, spec_list, E_meemum, err, out_file = perplex.equilibrate(diffComp, Pc, T-273.15)
    specAr = np.array(spec_list)
    success=0
    E=0
    if "Bulk_rs" in spec_list:
        success=1
        indx=spec_list.index("Bulk_rs")
        E = E_meemum
        if E is None:
            raise ExternalToolError(
                f"Perple_X returned an assemblage but no enthalpy (see {out_file})")
        newCompDict=copy_dict_entries(ddicts[indx],Comp.keys())
        newCompDict["IOM"]= orgFrac*100
        for key in newCompDict:    
            newCompDict[key] *= (1/100)
        for key in Comp:
            newCompDict[key]=Comp[key]
        for key in AqComp:
            if WOW.is_dissolved_only(key):
                continue
            newCompDict[key] = newCompDict.get(key, 0) + AqComp[key]
    else:
        newCompDict=diffComp
        if err and err[0] in _PERPLEX_SETUP_ERRORS:
            raise ExternalToolError(f"Perple_X (meemum) setup error ver{err[0]}: {err[1]} "
                                    f"(see {out_file})")
        warn("perplex_no_assemblage",
             "Perple_X returned no stable assemblage (no Bulk_rs); keeping the previous mineralogy"
             + (f"; meemum error ver{err[0]}: {err[1]}" if err else ""),
             T_K=round(T, 2), P_kbar=round(Pc, 4))

    newCompDict = normalize_dictionary_values(newCompDict)


    rxn = None
    if success and T_prev is not None and 273.15 <= T_prev < T:
        h2, c2 = bulk_enthalpy_cp(ddicts, spec_list)
        rows1, names1, _, err1, out1 = perplex.equilibrate(diffComp, Pc, T_prev-273.15)
        h1, c1 = bulk_enthalpy_cp(rows1, names1)
        if None in (h1, c1, h2, c2):
            warn("perplex_reaction_heat_failed",
                 "Perple_X gave no assemblage at the previous temperature; no reaction heat this step",
                 T_K=round(T, 2), T_prev_K=round(T_prev, 2), P_kbar=round(Pc, 4))
        else:
            rxn = (h2 - h1) - 0.5 * (c1 + c2) * (T - T_prev)

    newOrgT=T
    volatiles={}

    #E=0 # The enthalpy reported from perplex is super unstable, leading to issues. Need to think about how to fix.

    return newCompDict, ddicts, specAr, E, newOrgT, volatiles, success, rxn, sumComp

def normalize_dictionary_values(dictionary):
    '''
        Normalize the values of a dictionary so that they sum to 1
    '''
    # Calculate the sum of values in the dictionary
    total_sum = sum(dictionary.values())
    # Normalize the values so that they sum to 1
    normalized_dict = {key: value / total_sum for key, value in dictionary.items()}
    return normalized_dict

def copy_dict_entries(original_dict, keys_to_copy):
    '''
        Copy specific keys from one dictionary to a new one
    '''
    new_dict = {}
    for key in keys_to_copy:
        if key in original_dict:
            new_dict[key] = original_dict[key]
    return new_dict
