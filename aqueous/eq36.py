import sys
import numpy as np
import os
import decimal
import platform
import subprocess
import matplotlib.pyplot as plt

import WOW
from diagnostics import ExternalToolError, InputFileError, warn

# Directories are configured in WOW.py
modDir=WOW.main_directory


# File locations
eq36_dir=WOW.eq36_bin_directory
eq3_ex=eq36_dir+"eq3nr"
eq6_ex=eq36_dir+"eq6"
eq36_db_dir=WOW.eq36_db_directory
eqFileLoc=modDir+"aqueous/eq36_files/"
eq6master=modDir+"aqueous/eq36_files/master.6i"
eq3master=modDir+"aqueous/eq36_files/master.3i"

ctx = decimal.Context()
ctx.prec = 10


def checkEQfileExist(name,ind):
    '''
        Make sure EQ6 input file exists before running
    '''
    return os.path.isfile(eqFileLoc+name+str(ind)+".6i")
    


def copy_text_file(original_file, copied_file):
    '''
        Copy a text file
    '''
    try:
        with open(original_file, 'r') as original:
            content = original.read()
        with open(copied_file, 'w') as copied:
            copied.write(content)
    except OSError as e:
        raise InputFileError(f"could not copy '{original_file}' to '{copied_file}': {e}") from e

def copyMasters(name,r):
    '''
        Copies the template EQ36 input files into new files specific for certain grid cells
    '''
    #print("t1")
    copy_text_file(eq6master, eqFileLoc+name+str(r)+'.6i')
    copy_text_file(eq3master, eqFileLoc+name+str(r)+'.3i')

def rename6p_to_6i(file6p,file6i):
    '''
        Change EQ6 pickup file to input file
    '''
    #print("t2")
    copy_text_file(file6p, file6i)


def updateTemp6i(temp,file6i):
    '''
        Update temperature in EQ6i file
    '''
    #file6i = eq6file
    string = "|  [x] ( 0) Constant temperature:                                              |"
    scientific_notation = "{:.5e}".format(temp)
    stringReplace = "|             Value (C)         | "+scientific_notation+"| (tempcb)                        |\n"
    return replaceLine(file6i, string, stringReplace, 1)

def updateTemp3i(temp,file3i):
    '''
        Update temperature in EQ3i file
    '''
    #file3i = eq3file
    string = "|Temperature (C)         |"
    scientific_notation = "{:.5e}".format(temp)
    stringReplace = "|Temperature (C)         | "+scientific_notation+"| (tempc)                                |\n"
    return replaceLine(file3i, string, stringReplace, 0)

def updatePress3i(P,file3i):
    '''
        Update pressure in EQ3i file
    '''
    #file3i = eq3file
    string = "( 2) Value (bars)"
    scientific_notation = "{:.5e}".format(P)
    stringReplace = "|  [x] ( 2) Value (bars) | "+scientific_notation+"| (press)                                |\n"
    return replaceLine(file3i, string, stringReplace, 0)

def updatePress6i(P,file6i):
    '''
        Update pressure in EQ6i file
    '''
    #file6i = eq6file
    string = "|  [x] ( 2) Constant pressure:                                                 |"
    scientific_notation = "{:.5e}".format(P)
    stringReplace = "|             Value (bars)      | "+scientific_notation+"| (pressb)                        |\n"
    return replaceLine(file6i, string, stringReplace, 1)


def updateReactant3i(reactant, molality, name):
    '''
        Update reactant in EQ3i file
    '''
    file3i = eqFileLoc+name+".3i"
    string = "|"+reactant
    scientific_notation = "{:.5e}".format(molality)
    stringReplace = "|"+reactant.ljust(48," ")+"| "+scientific_notation+"|Molality        |\n"
    return replaceLine(file3i, string, stringReplace, 0)

def setBasisMolality(species, molality, name):
    '''
        Set the concentration of an aqueous basis species in a cell's EQ3NR input. Only the
        species' own concentration line is changed (not, e.g., a basis-switch line that
        mentions the same species); exactly one such line must exist.
    '''
    file3i = eqFileLoc + name + ".3i"
    with open(file3i) as f:
        lines = f.readlines()
    hits = [i for i, l in enumerate(lines)
            if l.startswith("|" + species + " ") and "|Molality" in l]
    if len(hits) != 1:
        raise InputFileError(f"expected one concentration line for {species} in {file3i}, found {len(hits)}")
    lines[hits[0]] = "|" + species.ljust(48, " ") + "| " + "{:.5e}".format(molality) + "|Molality        |\n"
    with open(file3i, "w") as f:
        f.writelines(lines)


def updateReactant(reactant, moles,name):
    '''
        Update reactant in EQ6i file
    '''
    file6i = eqFileLoc+name+".6i"
    string = reactant
    scientific_notation = "{:.5e}".format(moles)
    stringReplace = "|->|Amount remaining (moles) | "+scientific_notation+"| (morr(n))                          |\n"
    stringReplace2 = "|--->|dXi(n)/dXi (mol/mol)      | "+scientific_notation+"| (rkb(1,1,n))                    |\n"
    replaceLine(file6i, string, stringReplace2, 22)
    return replaceLine(file6i, string, stringReplace, 6)

def replaceLine(file, lineStart, lineReplace, endCount, required=True):
    '''
        Replace line in a text file: the line containing lineStart (endCount=0), or
        the line endCount lines after it. Raises InputFileError if the anchor line
        is not found, because the external tool would otherwise silently run with
        the template's old value.
    '''
    out = _replaceLine(file, lineStart, lineReplace, endCount)
    if out != "found" and required:
        raise InputFileError(f"could not find '{lineStart.strip()}' (offset {endCount}) "
                             f"in '{file}'; the input file was not updated")
    return out


def _replaceLine(file, lineStart, lineReplace, endCount):
    """
        Replace the line containing lineStart (endCount=0; every such line), or the
        line endCount lines after its first occurrence. Plain read/modify/write so it
        is safe to use from several threads (fileinput(inplace=True) redirects
        sys.stdout for the whole process).
    """
    with open(file) as f:
        lines = f.readlines()
    count = 0
    out = "not found"
    for idx, line in enumerate(lines):
        if count > 0:
            if count == endCount:
                lines[idx] = lineReplace
                out = "found"
            count = count + 1
        elif lineStart in line and "Couple (aux. sp.)" not in line:
            if endCount == 0:
                lines[idx] = lineReplace
                out = "found"
            else:
                count = 1
    with open(file, "w") as f:
        f.writelines(lines)
    return out


def copyPickup(file6i,file3p):
    """
        Replace the bottom half of the EQ6 input file with the EQ3NR pickup file
    """
    lineStart = "* Start of the bottom half of the input file                                   *"
    with open(file6i) as f:
        lines = f.readlines()
    for idx, line in enumerate(lines):
        if lineStart in line:
            lines = lines[:idx]
            break
    with open(file3p) as f:
        pickup = f.read()
    with open(file6i, "w") as f:
        f.writelines(lines)
        f.write(pickup)
    return

def extractVal(searchFor, retCurr):
    '''
        Obsolete
    '''
    if os.path.exists("tab"):
        fp = open("tab")
    else:
        print("no tab!")
        return "not found"
    now=0
    previousline="nope"
    for line in fp:
        if now==1:
            return line
        if searchFor in line:
            if retCurr == 0:
                return previousline
            else:
                now=1
        previousline=line
    return("not found")

def numberOfSteps(name):
    '''
        Return number of steps taken in EQ6 calculation
    '''
    count=0
    Xi = np.array([0])
    printActive=0
    try:
        with open(eqFileLoc+name+'.6o') as f:
            for line in f:
                if "Log Xi=" in line and printActive:
                    spl=line.split()
                    Xi = np.append(Xi,10**np.float64(spl[2]))
                    printActive=0
                if "--- Major Species by Contribution to Aqueous Mass Balances ---" in line:
                    count=count+1
                    printActive=1

                    
    except FileNotFoundError as e:
        raise ExternalToolError(f"EQ6 output '{eqFileLoc+name}.6o' not found") from e
    return count,Xi

def extractSpecie(spec,N,name):
    '''
        Extract solute specie from EQ6 output
    '''
    mSpec = np.zeros(N)
    count=-1
    try:
        with open(eqFileLoc+name+'.6o') as f:
            printActive=0
            for line in f:
                if printActive:
                    if spec in line:
                        splitLine = line.split()
                        mSpec[count]=np.float64(splitLine[1])
                        #aSpec[count]=np.float64(splitLine[4])
                        printActive=0
                    
                if "--- Major Species by Contribution to Aqueous Mass Balances ---" in line:
                    printActive=0
                if "--- Distribution of Aqueous Solute Species ---" in line:
                    printActive=1
                    count=count+1

    except FileNotFoundError as e:
        raise ExternalToolError(f"EQ6 output '{eqFileLoc+name}.6o' not found") from e
    return mSpec
        
def extractProduct(N,name):
    '''
        Extract product mineral from EQ6 output
    '''
    mSolids = dict()
    countdown=0
    count=-1
    try:
        with open(eqFileLoc+name+'.6o') as f:
            for line in f:
                if countdown>1:
                    countdown = countdown-1
                if countdown==1:
                    splitLine = line.split()
                    if np.size(splitLine)>0:
                        if splitLine[0] in mSolids:
                            mSolids[splitLine[0]][count]=np.float64(splitLine[1])
                        else:
                            mSolids[splitLine[0]]=np.zeros(N)*np.nan
                            mSolids[splitLine[0]][count]=np.float64(splitLine[1])
                    else:
                        countdown=0
                if "--- Grand Summary of Solid Phases (ES + PRS + Reactants) ---" in line:
                    countdown=5
                    count = count+1

    except FileNotFoundError as e:
        raise ExternalToolError(f"EQ6 output '{eqFileLoc+name}.6o' not found") from e
    return mSolids

def extractpH(name):
    '''
        Extract pH from EQ6 output file
    '''
    mSpec = np.array([])
    off=1
    try:
        with open(eqFileLoc+name+'.6o') as f:
            for line in f:
                if "NBS pH scale" in line and off==1:
                    off=0
                elif "NBS pH scale" in line and off==0:
                    splitLine = line.split()
                    mSpec=np.append(mSpec,np.float64(splitLine[3]))
                    off=1
            
    except FileNotFoundError as e:
        raise ExternalToolError(f"EQ6 output '{eqFileLoc+name}.6o' not found") from e
    return mSpec
    
# Output files EQ3NR/EQ6 may write for a run named <name><ind>
_EQ_OUTPUTS = (".3o", ".3p", ".3ib", ".6o", ".6p", ".6t", ".6tx", ".6ba", ".6bb", ".6ib")


def _timeout(tool):
    return getattr(WOW, "external_timeouts", {}).get(tool, 600)


class EQ6StartFailure(ExternalToolError):
    '''EQ6 could not compute the equilibrium at zero reaction progress.'''


def _db_for_pressure(P):
    '''
        Choose the EQ3/6 database by pressure (bars)
    '''
    if P < 500:
        return '500.d1'
    elif P < 1500:
        return '1kb.d1'
    elif P < 2500:
        return '2kb.d1'
    return '5kb.d1'


_DB_TLIMITS = {}


def temperature_limits(P):
    '''
        (min, max) temperature in deg C of the EQ3/6 database used at pressure P (bars),
        read from the header of the corresponding .d0 file
    '''
    db = _db_for_pressure(P)
    if db not in _DB_TLIMITS:
        lims = None
        d0 = eq36_db_dir + db.replace(".d1", ".d0")
        with open(d0, errors="replace") as f:
            lines = [next(f) for _ in range(40)]
        for i, l in enumerate(lines):
            if "Temperature limits" in l:
                lims = tuple(float(x) for x in lines[i + 1].split()[:2])
                break
        if lims is None:
            raise InputFileError(f"no temperature limits found in {d0}")
        _DB_TLIMITS[db] = lims
    return _DB_TLIMITS[db]


def extractElements(name):
    '''
        Final state of an EQ6 run: ({element: molality} of the aqueous solution, final
        mass of solvent water per kg at the start of the run)
    '''
    with open(eqFileLoc + name + ".6o", errors="replace") as f:
        lines = f.read().split("\n")
    start = None
    for i, l in enumerate(lines):
        if "Elemental Composition of the Aqueous Solution" in l:
            start = i
    if start is None:
        raise ExternalToolError(f"no elemental composition in EQ6 output {eqFileLoc + name}.6o")
    molal = {}
    for l in lines[start + 1:start + 60]:
        # rows: Element, mg/kg.sol, Molality -- or, when EQ6 knows the solution density,
        # Element, mg/L, mg/kg.sol, Molarity, Molality; the molality is always last
        parts = l.split()
        if len(parts) in (3, 5) and parts[0][0].isupper() and parts[0].isalpha():
            try:
                molal[parts[0]] = float(parts[-1])
            except ValueError:
                pass
        elif molal and not l.strip():
            break
    if "O" not in molal or "H" not in molal:
        raise ExternalToolError(f"could not read the elemental composition table in {eqFileLoc + name}.6o")
    solvent = 1.0
    import re as _re
    for l in lines:
        m = _re.search(r"mass of solvent water (?:de|in)creased from\s+([-\d.Ee+]+) to\s+([-\d.Ee+]+) kg", l)
        if m:
            solvent = float(m.group(2)) / float(m.group(1))
    return molal, solvent


def _clear_outputs(eqfile, keep=()):
    '''
        Delete outputs left by this cell's previous run, so a failed run can never
        be mistaken for a successful one by reading stale files.
    '''
    for ext in _EQ_OUTPUTS:
        if ext in keep:
            continue
        for d in (modDir, eqFileLoc):
            p = d + eqfile + ext
            if os.path.exists(p):
                os.remove(p)


def _run_tool(exe, db, infile, timeout, label, cell):
    '''
        Run EQ3NR or EQ6 in modDir (where they write their outputs). Raises
        ExternalToolError if the program cannot start, times out, exits with a
        non-zero code, or does not report "Normal exit".
    '''
    cmd = [exe, db, infile]
    try:
        r = subprocess.run(cmd, cwd=modDir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired as e:
        raise ExternalToolError(
            f"{label} did not finish within {timeout} s for {cell} and was stopped. "
            f"Command: {' '.join(cmd)}") from e
    except OSError as e:
        raise ExternalToolError(f"could not start {label} ({exe}): {e}") from e
    if label == "EQ6" and "failed at the initial value" in r.stdout:
        # convergence failure at the starting point: a soft failure (no result this step)
        raise EQ6StartFailure(f"EQ6 could not start for {cell}")
    if label == "EQ6" and "Programming error trap" in r.stdout:
        # EQ6's internal phase-rule / basis failure (e.g. "Couldn't find a set of
        # independent basis species reaction coefficients"): soft failure as well
        raise EQ6StartFailure(f"EQ6 internal error for {cell}: " + " ".join(
            l.strip() for l in r.stdout.split("Programming error trap")[1].splitlines()[:3]))
    if r.returncode != 0 or "Normal exit" not in r.stdout:
        tail = "\n".join(r.stdout.strip().splitlines()[-15:])
        raise ExternalToolError(
            f"{label} failed for {cell} (exit code {r.returncode}). Input: {infile}\n"
            f"Last lines of output:\n{tail}")
    return r.stdout


def moveFile(file, fileLoc, newLoc, required=False):
    '''
        Move file to new location. Raises ExternalToolError if a required file is missing.
    '''
    src = fileLoc + file
    if not os.path.exists(src):
        if required:
            raise ExternalToolError(f"expected output file '{src}' was not written")
        return
    os.replace(src, newLoc + file)


def _check_eq3(eqfile, P, temp):
    '''
        Returns True if EQ3NR produced a usable pickup file. If its Newton-Raphson
        solver did not converge, records a warning and returns False. Any other
        missing result is an error.
    '''
    p3 = eqFileLoc + eqfile + ".3p"
    if os.path.getsize(p3) > 0:
        return True
    o3 = eqFileLoc + eqfile + ".3o"
    with open(o3, errors="replace") as f:
        text = f.read()
    if "Hybrid Newton-Raphson iteration failed" in text:
        warn("eq3_no_convergence",
             "EQ3NR did not converge; this cell gets no aqueous results this step",
             cell=eqfile, T_C=round(temp, 2), P_bar=round(P, 1))
        return False
    raise ExternalToolError(
        f"EQ3NR wrote an empty pickup file for {eqfile} (T={temp:.2f} C, P={P:.1f} bar); see {o3}")


def _check_eq6(eqfile, P, temp):
    '''
        True if EQ6 finished its reaction path. If it could not, records a warning and
        returns False: the cell gets no aqueous result this step and is recalculated at the
        next one. (Before, the last completed step was kept; when EQ6 failed at its first
        step that was the unreacted starting solution, e.g. an HCl solution at pH 1.6,
        which then stayed in an ocean cell for 1.45 Gyr because nothing retriggered it.)
    '''
    with open(eqFileLoc + eqfile + ".6o", errors="replace") as f:
        text = f.read()
    if "Reaction path tracing has failed" in text:
        warn("eq6_path_failed",
             "EQ6 could not finish the reaction path; this cell gets no aqueous results this step",
             cell=eqfile, T_C=round(temp, 2), P_bar=round(P, 1))
        return False
    return True


def executeEQ6(tempK,Pa,name,ind):
    '''
        Execute EQ6 input file (used only by the obsolete runEq6)
    '''
    P = Pa*10**-5 # convert to bars
    temp=tempK-273.15

    eq6file=name+ind
    eq6ifile=eqFileLoc+name+ind+".6i"
    eq6pfile=eqFileLoc+name+ind+".6p"
    rename6p_to_6i(eq6pfile,eq6ifile)

    updateTemp6i(temp,eq6ifile)
    updatePress6i(P,eq6ifile)

    dbStr = _db_for_pressure(P)
    _clear_outputs(eq6file, keep=(".3o", ".3p"))
    _run_tool(eq6_ex, eq36_db_dir+dbStr, eq6ifile, _timeout("eq6"), "EQ6", eq6file)
    moveFile(eq6file+".6o",modDir,eqFileLoc, required=True)
    for ext in (".6tx", ".6t", ".6p", ".6bb", ".6ba", ".6ib"):
        moveFile(eq6file+ext,modDir,eqFileLoc)
    _check_eq6(eq6file, P, temp)
    return 0


def runModel(tempK,Ppascal,name,ind):
    '''
        Run EQ3NR and then EQ6 for one grid cell.
        Returns True on success, False if EQ3NR did not converge, EQ6 could not start, or
        EQ6 could not complete its reaction path (each recorded as a warning).
        Raises ExternalToolError if either program fails otherwise.
    '''
    P = Ppascal*10**-5 # convert to bars
    temp=tempK-273.15

    eqfile=name+ind
    eq3ifile=eqFileLoc+name+ind+".3i"
    eq3pfile=eqFileLoc+name+ind+".3p"
    eq6ifile=eqFileLoc+name+ind+".6i"

    updateTemp3i(temp,eq3ifile)
    updateTemp6i(temp,eq6ifile)
    updatePress3i(P,eq3ifile)
    updatePress6i(P,eq6ifile)

    dbStr = _db_for_pressure(P)
    _clear_outputs(eqfile)

    _run_tool(eq3_ex, eq36_db_dir+dbStr, eq3ifile, _timeout("eq3"), "EQ3NR", eqfile)
    moveFile(eqfile+".3p",modDir,eqFileLoc, required=True)
    moveFile(eqfile+".3o",modDir,eqFileLoc, required=True)
    moveFile(eqfile+".3ib",modDir,eqFileLoc)
    if not _check_eq3(eqfile, P, temp):
        return False

    copyPickup(eq6ifile,eq3pfile)
    try:
        _run_tool(eq6_ex, eq36_db_dir+dbStr, eq6ifile, _timeout("eq6"), "EQ6", eqfile)
    except EQ6StartFailure as e:
        kind = "eq6_internal_error" if "internal error" in str(e) else "eq6_start_failed"
        warn(kind, f"{e}; this cell gets no aqueous results this step",
             cell=eqfile, T_C=round(temp, 2), P_bar=round(P, 1))
        return False
    moveFile(eqfile+".6o",modDir,eqFileLoc, required=True)
    for ext in (".6tx", ".6t", ".6p", ".6bb", ".6ba", ".6ib"):
        moveFile(eqfile+ext,modDir,eqFileLoc)
    return _check_eq6(eqfile, P, temp)

def updateAQ(H2,Cl, dir):
    '''
        Update H2 and Cl in EQ3i file
    '''
    updateReactant3i("H2(aq)", H2, dir)
    updateReactant3i("Cl-", Cl, dir)

# MUST UPGRADE
def updateReacts(rs,name):
    '''
        Update reactants. Obsolete?
    '''
    for i in rs:
        if not i=="H2O":
            updateReactant(convert2EQ(i),rs[i],name)

# MUST UPGRADE!!!!!
def convert2EQ(name):
    '''
        Add (aq) to end of specie name
    '''
    return name+"(aq)"

def updateRock(Q,S,C,K,N,L,B,F,P,Mn,CO2,CO,NH3,M,Fm,CH4,name):
    '''
        Update specific reactants
        Obsolete
    '''
    updateReactant("Quartz", Q,name)
    updateReactant("H2S(aq)", S,name)
    updateReactant("Corundum", C,name)
    updateReactant("K2O", K,name)
    updateReactant("Na2O", N,name)
    updateReactant("Lime", L,name)
    updateReactant("Bunsenite", B,name)
    updateReactant("FeO", F,name)
    updateReactant("Periclase", P,name)
    updateReactant("Manganosite", Mn,name)
    updateReactant("CO2(aq)", CO2,name)
    updateReactant("CO(aq)", CO,name)
    updateReactant("NH3(aq)", NH3,name)
    updateReactant("Methanol(aq)", M,name)
    updateReactant("Formaldehyde(aq)", Fm,name)
    updateReactant("Methane(aq)", CH4,name)

def extractAq(N,name):
    '''
        Extract specie from EQ6 file
    '''
    mAq = dict()
    aAq = dict()
    countdown=0
    count=-1
    try:
        with open(eqFileLoc+name+'.6o') as f:
            for line in f:
                if countdown>1:
                    countdown = countdown-1
                if countdown==1:
                    splitLine = line.split()
                    if np.size(splitLine)>0:
                        if splitLine[0] in mAq:
                            mAq[splitLine[0]][count]=np.float64(splitLine[1])
                            aAq[splitLine[0]][count]=np.float64(splitLine[4])
                        else:
                            mAq[splitLine[0]]=np.zeros(N)*np.nan
                            mAq[splitLine[0]][count]=np.float64(splitLine[1])
                            aAq[splitLine[0]] = np.zeros(N) * np.nan
                            aAq[splitLine[0]][count] = np.float64(splitLine[4])
                    else:
                        countdown=0
                if "--- Distribution of Aqueous Solute Species ---" in line:
                    countdown=5
                    count = count+1

    except FileNotFoundError as e:
        raise ExternalToolError(f"EQ6 output '{eqFileLoc+name}.6o' not found") from e
    return mAq, aAq

def extractFug(N,name):
    '''
        Extract gas fugacity from EQ6 file
    '''
    fugs = dict()
    countdown=0
    count=-1
    try:
        with open(eqFileLoc+name+'.6o') as f:
            for line in f:
                if countdown>1:
                    countdown = countdown-1
                if countdown==1:
                    splitLine = line.split()
                    if np.size(splitLine)>0:
                        if splitLine[0] in fugs:
                            try:
                                fugs[splitLine[0]][count]=np.float64(splitLine[2])
                            except ValueError:
                                fugs[splitLine[0]][count]=0
                        else:
                            fugs[splitLine[0]]=np.zeros(N)*np.nan
                            try:  
                                fugs[splitLine[0]][count]=np.float64(splitLine[2])
                            except ValueError: 
                                fugs[splitLine[0]][count]=0
                    else:
                        countdown=0
                if "--- Fugacities ---" in line:
                    countdown=5
                    count = count+1

    except FileNotFoundError as e:
        raise ExternalToolError(f"EQ6 output '{eqFileLoc+name}.6o' not found") from e
    return fugs

def extractEnd(diction):
    '''
        Extract last concentration value from an array of concentrations along EQ6 reaction output
    '''
    ends = dict()
    for i in diction:
        ends[i]=diction[i][-1]
    return ends

def float_to_str(f):
    """
    Convert the given float to a string,
    without resorting to scientific notation
    """
    if np.isnan(f):
        f=0.0
    d1 = ctx.create_decimal(repr(f))
    return format(d1, 'f')

def updateSpecialReactantElement(El,value,fname):
    '''
        Updates the elemental abundance of one element of an EQ6 special reactant
    '''
    filename=fname
    with open(filename, 'r') as file:
        lines = file.readlines()

    found = False
    for i, line in enumerate(lines):
        if "|--->|"+El+" " in line and "(uesri(i,n), cesri(i,n))" in line:
            # Replace the numeric value with the new value
            if len(El)>1:
                new_line = "|--->|"+El+"      |"+"{:0.16e}".format(value)+"| (uesri(i,n), cesri(i,n))                |\n"
            else:
                new_line = "|--->|"+El+"       |"+"{:0.16e}".format(value)+"| (uesri(i,n), cesri(i,n))                |\n"
            lines[i] = new_line
            found = True

    if not found:
        raise InputFileError(f"element '{El}' has no special-reactant line in '{filename}' "
                             f"(add it to aqueous/eq36_files/master.6i)")

    with open(filename, 'w') as file:
        file.writelines(lines)


# Obsoslete
def reweightSpecialReactant(values,massW):
    '''
        Obsolete
    '''
    newDict={}
    elD={"H":1,"C":12.01,"Mg":24.31,"Si":28.09,"Fe":55.85,"Ca":40.08,"Na":22.99,"Al":26.98,"K":39.10,"O":16,"S":32.07,"N":14.01}
    sumM=0
    sumKG=0
    for i in elD:
        if i in values:
            sumKG+=values[i]
            newDict[i]=values[i]/elD[i]
            sumM+=newDict[i]
    newM=0
    if sumM==0:
        return {},0.0
    for i in newDict:
        newDict[i]=newDict[i]/sumM
        newM+=newDict[i]*elD[i]
    newM=newM/1000
    moles=sumKG/massW/newM
    return newDict, moles
    

def updateSpecialReactant(values,ni):
    '''
        Updates the elemental abundances of an EQ6 special reactant
    '''
    name = eqFileLoc+ni+".6i"
    elementList=["H","C","S","N","Mg","Si","Fe","Ca","Na","Al","K","O"]
    # H2O is the solvent and Cl enters EQ3NR as the Cl- basis species, so neither is
    # part of the reactant
    unknown = sorted(set(values) - set(elementList) - {"H2O", "Cl"})
    if unknown:
        raise InputFileError(
            f"EQ6 special reactant for {ni} would silently drop {unknown}: only "
            f"{elementList} are supported (eq36.py elementList and master.6i)")
    for i in elementList:
        if i in values:
            updateSpecialReactantElement(i,values[i],name)
        else:
            updateSpecialReactantElement(i,0.0,name)
    updateSpecReactant("d0001",1.0,name)


def updateSpecReactant(reactant, moles,name):
    '''
        Appendage of above function
    '''
    file6i = name
    string = reactant
    scientific_notation = "{:.5e}".format(moles)
    stringReplace = "|->|Amount remaining (moles) | "+scientific_notation+"| (morr(n))                          |\n"
    stringReplace2 = "|--->|dXi(n)/dXi (mol/mol)      | "+scientific_notation+"| (rkb(1,1,n))                    |\n"
    replaceLine(file6i, string, stringReplace2, 46)
    return replaceLine(file6i, string, stringReplace, 6)

