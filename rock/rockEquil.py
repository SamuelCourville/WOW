import os
import rpy2.robjects as robjects
import numpy as np
from scipy.special import erf
import platform
import re
import subprocess

import WOW
from diagnostics import ExternalToolError, InvalidStateError, MassBalanceError, warn

##### UPDATE THIS LINE
mainDir=WOW.main_directory
rcrust_dir=WOW.rcrust_directory

### other directories to execute RCrust and Perple_X
codeDir = rcrust_dir+"code/"
inputDir=rcrust_dir+"Projects/WOW/Inputs/WOW.txt"
outputDir=rcrust_dir+"Projects/WOW/Outputs/WOW_output_meemum.txt"
mainScript=rcrust_dir+"code/main.r"
rockEquilDir=mainDir+"rock"
fileRData = rcrust_dir+"Projects/WOW/WOW.RData"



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


def rockEquil(Comp,AqComp,P,T,prevOrgT):
    '''
        Executes Perple_X on grid cell's composition
    '''
    if "IOM" in Comp:
        org = Comp["IOM"]
    else:
        org=0


    fN=inputDir
    RCrustProjName="WOW"
    Pc = P/100000/1000 #convert from pascals to kbar

    diffComp = {} # composition minus IOM
    sumComp = 0
    for key in Comp:    
        if not key=="IOM": #Ignore IOM component
            diffComp[key]=Comp[key]
            sumComp += Comp[key]
    for key in AqComp:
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



    updateRCrustInput(fN,Pc,T,diffComp)
    executeRCrust(RCrustProjName)


    ddicts, specs = extractRData()
    spec_list = list(specs)
    specAr = np.array(spec_list)
    success=0
    E=0
    if "Bulk_rs" in specs:
        success=1
        indx=specs.index("Bulk_rs")
        #E = ddicts[indx]['Enthalpy (J/kg)']
        E = getSolidEnthalpy(outputDir)
        if E is None:
            raise ExternalToolError(
                f"Perple_X returned an assemblage but no enthalpy in '{outputDir}'")
        newCompDict=copy_dict_entries(ddicts[indx],Comp.keys())
        newCompDict["IOM"]= orgFrac*100
        for key in newCompDict:    
            newCompDict[key] *= (1/100)
        for key in Comp:
            newCompDict[key]=Comp[key]
        for key in AqComp:
            newCompDict[key] = newCompDict.get(key, 0) + AqComp[key]
    else:
        newCompDict=diffComp
        warn("perplex_no_assemblage",
             "Perple_X returned no stable assemblage (no Bulk_rs); keeping the previous mineralogy",
             T_K=round(T, 2), P_kbar=round(Pc, 4))

    newCompDict = normalize_dictionary_values(newCompDict)


    newOrgT=T
    volatiles={}

    #E=0 # The enthalpy reported from perplex is super unstable, leading to issues. Need to think about how to fix.

    return newCompDict, ddicts, specAr, E, newOrgT, volatiles, success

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



def executeRCrust(pN):
    '''
        Execute an RCrust project input file
    '''
    # Remove the previous results so a failed run can never be read as this one's
    for f in (fileRData, outputDir):
        if os.path.exists(f):
            os.remove(f)
    timeout = getattr(WOW, "external_timeouts", {}).get("rcrust", 600)
    cmd = ["Rscript", mainScript, pN]
    try:
        r = subprocess.run(cmd, cwd=codeDir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired as e:
        raise ExternalToolError(f"Rcrust/Perple_X did not finish within {timeout} s and was stopped") from e
    except OSError as e:
        raise ExternalToolError(f"could not start Rscript: {e}") from e
    if r.returncode != 0 or "Done with calculations" not in r.stdout or not os.path.exists(fileRData):
        tail = "\n".join(r.stdout.strip().splitlines()[-20:])
        raise ExternalToolError(
            f"Rcrust/Perple_X failed for project {pN} (exit code {r.returncode}). Input: {inputDir}\n"
            f"Last lines of output:\n{tail}")

def updateRCrustInput(fN,P,T,Comp):
    '''
        Update and RCrust project input file
    '''
    #line 16 and 17
    line16="x_n<-1"
    line17="y_n<-1"
    replace_line_in_file(fN, 16, line16, fN)
    replace_line_in_file(fN, 17, line17, fN)

    #line 25
    Tc = T-273.15
    line25="pt_definitions<-list(\"{1;1}_{1;1}\"=c(\""+str(P)+"+0*y_i\",\""+str(Tc)+"+0*x_i\"))"
    replace_line_in_file(fN, 25, line25, fN)

    #lines 34 and 40
    line34="major_elements<-c("
    line40="bulk_definitions<-c(list(\"{1;1}_{1;1}\"=c("
    for X in Comp:
        strAdd = "\""+X+"\","
        valAdd = "\""+str(Comp[X])+"\","
        line34=line34+strAdd
        line40=line40+valAdd
    line34=line34[:-1]
    line34=line34+")"
    line40=line40+"\"100\")))"
    replace_line_in_file(fN, 34, line34, fN)
    replace_line_in_file(fN, 40, line40, fN)


# This is a function that I may eventuall;y write to extract the speciation of the fluids
#def extractPhaseSpeciation(file_path):
#    
#

def convert_rdata_list_to_dict(file_path):
    '''
        Converts the RCrust rdata output into a python dictionary
    '''
    r = robjects.r
    r.load(file_path)
    r_mat = r['crust'][0][0]
    
    rowNames=r.rownames(r_mat)
    colNames=r.colnames(r_mat)
    
    py_dicts = convert_float_matrix_to_dict(r_mat, colNames, rowNames)
    return py_dicts, rowNames

def convert_float_matrix_to_dict(float_matrix, colnames,rownames):
    '''
        Converts matrix of RCrust output into dictionary
    '''
    ncol=len(colnames)
    nrow=len(rownames)
    data = list(float_matrix)
    result_dicts = [{colnames[j]: data[j*nrow+i] for j in range(0,ncol)} for i in range(nrow)]
    return result_dicts


def extractRData():
    '''
        Extract Rdata from RCrust output file
    '''
    RDataLoc = fileRData
    dataDict = convert_rdata_list_to_dict(RDataLoc)
    return dataDict


def replace_line_in_file(file_path, line_number, replacement_text, output_file_path):
    '''
        Replaces a line in a file. Used to update input files.
    '''
    with open(file_path, 'r') as file:
        lines = file.readlines()

    if 1 <= line_number <= len(lines):
        # Lines are addressed by number; make sure it is the setting we mean to change
        if "<-" in replacement_text:
            prefix = replacement_text.split("<-")[0] + "<-"
            if not lines[line_number - 1].startswith(prefix):
                raise InvalidStateError(
                    f"line {line_number} of '{file_path}' should set '{prefix}' but is: "
                    f"{lines[line_number - 1].strip()[:80]!r}. The Rcrust input file layout "
                    f"differs from what rockEquil.py expects.")
        lines[line_number - 1] = replacement_text + '\n'

        with open(output_file_path, 'w') as file:
            file.writelines(lines)
    else:
        raise InvalidStateError(f"cannot replace line {line_number} of '{file_path}': "
                                f"it has only {len(lines)} lines")


def find_line_in_file(file_path, search_string):
    """
    Reads a text file and returns the line that includes the specific string.

    Parameters:
    file_path (str): The path to the text file.
    search_string (str): The string to search for in the file.

    Returns:
    str: The line containing the search string, or None if the string is not found.
    """
    try:
        with open(file_path, 'r') as file:
            for line in file:
                if search_string in line:
                    return line.strip()
        return None
    except FileNotFoundError as e:
        raise ExternalToolError(f"Perple_X output '{file_path}' not found") from e

def extract_scientific_notation(string):
    '''
        extracts scientific notation
    '''
    match = re.search(r'[-+]?\d*\.\d+E[-+]?\d+', string)
    if match:
        return float(match.group(0))
    else:
        return None

def getSolidEnthalpy(file_path):
    '''
        Searches Perple_X output file to find solid enthalpy value
    '''
    search_string="Solid Enthalpy (J/kg)"
    meemum_line=find_line_in_file(file_path, search_string)
    if meemum_line is None:
        meemum_line = find_line_in_file(file_path,"Enthalpy (J/kg)")
    solid_enthalpy=extract_scientific_notation(meemum_line)
    return solid_enthalpy





