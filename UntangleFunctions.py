


from Bio.PDB.Structure import Structure#, parse_pdb_header
from Bio.PDB.PDBIO import PDBIO
from Bio.PDB import PDBParser
from Bio.PDB.Atom import Atom
# from typing import List # if your version of python is older than 3.9 uncomment this and replace instances of "list[" with "List[" 
import os
import subprocess
from time import sleep
import numpy as np
import shutil
import itertools
from time import time

NUM_THREADS=14

RAPIDMODE=False # everything is separated by 1 macrocycle. Also reduces max solver time per round as of commenting



NO_UNRESTRAINED=True
NO_INDIV_WEIGHTS=False
SITES_FORMULATION=True

QUICK_TEST_MODE=False

RING_NAME_GROUPING=False # Note argument forbid_CECD12_changes in LinearOptimizer.solve()
TEMP_SCORE_WITH_FIRST_PROTEIN_ALTLOC_ONLY=True # Because generating data is incredibly slow with multiple altlocs.  # TODO replace with generating for each altloc in parallel then taking average.
ALWAYS_PRINT_CURRENT_CLASHES=False

TEMP_TEST_CHILD_PARENT={}
#TEMP_TEST_CHILD_PARENT={c:"A" for c in "GH"} | {c:"B" for c in "IJ"} | {c:"C" for c in "KL"} | {c:"D" for c in "MN"} | {c:"E" for c in "OP"} | {c:"F" for c in "QR"}


SINGLE_ALTLOC_SOLVENT=False

# Global, can be changed by command line arg. Determines radius searched in conf. A for possible clashes. If two atom
# altlocs in conformation A are within this radius, then check for clash geomections between all altlocs of the two
# atoms. This is a very bad implementation. 
cross_conf_clash_radius=20 


# ########### LP Solver options ###########
import pulp; from enum import Enum
class Solver(Enum):
    COIN=pulp.PULP_CBC_CMD
    CPLX_PY=pulp.CPLEX_PY
    CPLX_CMD=pulp.CPLEX_CMD # NOTE Need to follow "Additional environment variables per solver" section in this guide: https://coin-or.github.io/pulp/guides/how_to_configure_solvers.html
# TODO fix, it doesnt seem to fail if cplx is missing
# try:
#     # TODO check this fails if CPLX isn't set up correctly
#     ILP_solver=Solver.CPLX_CMD
#     test=ILP_solver.value()
# except:
#     print("CPLX not available. Switching to COIN.")
#     ILP_solver=Solver.COIN
ILP_solver=Solver.COIN



ATOMS = ('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr'
       +' Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe').split()
NUM_E = {}
i = 0
for symbol in ATOMS:
    #TODO ions
    i+=1
    NUM_E[symbol] = i

UNTANGLER_WORKING_DIRECTORY=os.path.join(os.path.dirname(os.path.abspath(__file__)),"")


def get_out_path(model_handle,out_tag):
    output_dir = os.path.join(UNTANGLER_WORKING_DIRECTORY,"output","")
    return f"{output_dir}{model_handle}_{out_tag}.pdb"

def model_handle(model_handle_or_path):
    assert type(model_handle_or_path)==str
    if model_handle_or_path[-4:]==".pdb":
        return os.path.basename(model_handle_or_path)[:-4]
    else: 
        # assume is already a handle
        assert os.path.sep not in model_handle_or_path
        return model_handle_or_path


def pdb_data_dir():
    return os.path.join(UNTANGLER_WORKING_DIRECTORY,"data","")

def separated_conformer_pdb_dir():
    return os.path.join(UNTANGLER_WORKING_DIRECTORY,"output","conformer_subsets","")


def get_header(pdb_file_path):
    header = ""
    with open(pdb_file_path,'r') as f:  # TODO try just saving header to structure
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                break
            header += line
    return header

def save_structure(structure:Structure,header_reference_file_path,out_path,comments_to_write=None):
    io = PDBIO()

    io.set_structure(structure)
    out_folder_path = os.path.dirname(out_path)
    tmp_path = out_folder_path+"structure_combined_tmp.pdb"
    io.save(tmp_path)

    header = ""
    if comments_to_write is not None:
        header=comments_to_write
    header += get_header(header_reference_file_path)

    with open(tmp_path,'r') as f:
        with open(out_path,'w') as f2: 
            f2.write(header)
            f2.write(f.read())
    os.remove(tmp_path)

def get_score(score_file,phenixgeometry_only=False,verbose=True):
    assert os.path.exists(score_file), f"{score_file} does not exist"
    with open(score_file,'r') as f:
        for line in f: 
            if line.strip().strip('\n') == "":
                continue
            if verbose:
                print(line.strip('\n'))
            combined_score,wE_score,Rwork, Rfree = [float(v) for v in line.split()[:4]]
            if verbose:
                if phenixgeometry_only:
                    print(f"Python read wE (quick): {wE_score}")
                else:
                    print(f"Python read wE: {wE_score}")
            if verbose:
                print()
            return combined_score,wE_score,Rwork, Rfree


def create_clashes_file(pdb_file_path,turn_off_cdl=False,reflections_for_R:str=None,skip_fail=False,timeout_mins=5): 
    #TODO
    return create_score_file(pdb_file_path,turn_off_cdl=turn_off_cdl,reflections_for_R=reflections_for_R,skip_fail=skip_fail,timeout_mins=timeout_mins,TEMP_force_all_altlocs=True)

def create_score_file(pdb_file_path,turn_off_cdl=False,reflections_for_R:str=None,skip_fail=False,timeout_mins=5,TEMP_force_all_altlocs=False): 
    # model_and_reflections_for_R overrides the R and R free values in the pdb path.
    
    holton_folder_path = UNTANGLER_WORKING_DIRECTORY+"StructureGeneration/"

    #generate_holton_data_shell_file=self.holton_folder_path+'GenerateHoltonData.sh'
    assert pdb_file_path[-4:]==".pdb"
    handle = os.path.basename(pdb_file_path)[:-4]
    #generate_holton_data_shell_file=self.holton_folder_path+'GenerateHoltonDataOriginal.sh' # for testing...
    generate_holton_data_shell_file=holton_folder_path+'GenerateHoltonData.sh'

    score_file=score_file_name(pdb_file_path,turn_off_cdl=turn_off_cdl,TEMP_force_all_altlocs=TEMP_force_all_altlocs)
    if os.path.exists(score_file):
        os.remove(score_file)

    if TEMP_SCORE_WITH_FIRST_PROTEIN_ALTLOC_ONLY and not TEMP_force_all_altlocs:
        new_pdb_file_path=f"{UNTANGLER_WORKING_DIRECTORY}/StructureGeneration/output/{handle}_temp1altloc.pdb"
        prepare_pdb(pdb_file_path,new_pdb_file_path,
                    altlocs_allowed=sorted(list(get_altlocs_from_pdb(pdb_file_path)[0]))[0])
        pdb_file_path=new_pdb_file_path

    assert os.path.exists(pdb_file_path)
    max_attempts=5
    i=0
    # Sometimes get seg faults
    while i < max_attempts and not os.path.exists(score_file):
        if i >0:
            print("Error, retrying")
        i+=1 
        sleep(1)
        print("--==--")
        #rel_path = os.path.relpath(pdb_file_path,start=holton_folder_path)
        rel_path = os.path.abspath(pdb_file_path)

        args = ["bash", f"{generate_holton_data_shell_file}",f"{rel_path}"]
        if turn_off_cdl:
            args.append("-C")
        if reflections_for_R is not None:
            Rwork,Rfree=get_R(pdb_file_path,reflections_for_R)
            args+= ["-W",str(Rwork),"F",str(Rfree)]
        print (f"|+ Running: {' '.join(args)}")
        try:
            subprocess.run(args,timeout=60*timeout_mins)#,stdout=log)
        except Exception as e:
            print(f"Error: {e}")
    if os.path.exists(score_file):
        print("finished")
        print("--==--")
    elif skip_fail:
        print("failed!")
    else:
        raise Exception(f"Failed to locate expected output file {score_file}")    


    return score_file

def copy_model_and_geo(source,dest):
    # Copies the model to a path and the corresponding geometry/score files to the expected paths given the new model name
    shutil.copy(source,dest)
    old_handle,new_handle = [model_handle(f)+("_temp1altloc" if TEMP_SCORE_WITH_FIRST_PROTEIN_ALTLOC_ONLY else "") for f in (source,dest)]
    geo_dir=f"{UNTANGLER_WORKING_DIRECTORY}/StructureGeneration/HoltonOutputs/"

    for suffix in [".geo","_clashes.txt","_score.txt"]:
        shutil.copy(f"{geo_dir}{old_handle}{suffix}",f"{geo_dir}{new_handle}{suffix}")

def clear_geo(excluded_suffixes=["_start.geo","_fmtd.geo"]):
    holton_folder_path = os.path.join(UNTANGLER_WORKING_DIRECTORY,"StructureGeneration","")
    geo_path = os.path.join(holton_folder_path,"HoltonOutputs")
    for filename in os.listdir(geo_path):
        if filename.endswith(".geo"):
            for suffix in excluded_suffixes:
                 if filename.endswith(suffix):
                     break
            else: 
                os.remove(os.path.join(geo_path,filename))

def score_file_name(model_handle_or_path,turn_off_cdl=False,TEMP_force_all_altlocs=False):
    if TEMP_SCORE_WITH_FIRST_PROTEIN_ALTLOC_ONLY and not TEMP_force_all_altlocs:
        model_handle_or_path=model_handle(model_handle_or_path)+"_temp1altloc"
    handle = model_handle(model_handle_or_path)+("_noCDL" if turn_off_cdl else "")
    return os.path.join(UNTANGLER_WORKING_DIRECTORY,"StructureGeneration",'HoltonOutputs',f'{handle}_score.txt')

def geo_file_name(model_handle_or_path,turn_off_cdl=False):
    if TEMP_SCORE_WITH_FIRST_PROTEIN_ALTLOC_ONLY:
        model_handle_or_path=model_handle(model_handle_or_path)+"_temp1altloc"
    handle = model_handle(model_handle_or_path)+("_noCDL" if turn_off_cdl else "")
    return os.path.join(UNTANGLER_WORKING_DIRECTORY,"StructureGeneration","HoltonOutputs",f"{handle}.geo")

def assess_geometry_wE(pdb_file_path,turn_off_cdl=False):
    score_file = create_score_file(pdb_file_path,turn_off_cdl=turn_off_cdl)
    return get_score(score_file)

            
WATER_RESNAMES = ["HOH"]
SOLVENT_RESNAMES = ["HOH"," NA", " CL"," MN"]
def res_is_water(res):
    #return res.get_id()[0]!= " " or res.get_resname() in WATER_RESNAMES
    return res.get_resname() in WATER_RESNAMES
def res_is_het(res):
    return res.get_id()[0]!= " "
            

def get_R(pdb_file_path,reflections_path):
   

    print("--==--")
    #rel_path = os.path.relpath(pdb_file_path,start=holton_script_path)
    get_R_data_shell_file = f"{UNTANGLER_WORKING_DIRECTORY}/StructureGeneration/GetRData.sh"
    args=["bash", f"{get_R_data_shell_file}",f"{pdb_file_path}",f"{reflections_path}"]
    print (f"|+ Running: {' '.join(args)}")
    subprocess.run(args)#,stdout=log)
    print("finished")
    print("--==--")

    log_file = f"{UNTANGLER_WORKING_DIRECTORY}/StructureGeneration/output/SF_check_{model_handle(pdb_file_path)}.log"

    Rwork=Rfree=None
    with open(log_file,'r') as f:
        for line in f:
            if line.startswith("  r_work:"):
                Rwork = float(line.split(" ")[-1])
            if line.startswith("  r_free:"):
                Rfree= float(line.split(" ")[-1])
                assert Rwork!=None
                break
    print(Rwork,Rfree)
    return Rwork,Rfree




# nonH_fullname_list is with whitespaces
# quite possibly the worst parser ever written.
def H_get_parent_fullname(resname, H_name:str,nonH_fullname_list:list[str],debug_none_return=True): 
        # XXX
        extra_cif_restraints=\
"""FOL N1  C2   SING Y N 1  
FOL N1  C8A  SING Y N 2  
FOL N1  HN1  SING N N 3  
FOL C2  NA2  SING N N 4  
FOL C2  N3   DOUB Y N 5  
FOL NA2 HN21 SING N N 6  
FOL NA2 HN22 SING N N 7  
FOL N3  C4   SING Y N 8  
FOL C4  O4   DOUB N N 9  
FOL C4  C4A  SING Y N 10 
FOL C4A N5   SING Y N 11 
FOL C4A C8A  DOUB Y N 12 
FOL N5  C6   DOUB Y N 13 
FOL C6  C7   SING Y N 14 
FOL C6  C9   SING N N 15 
FOL C7  N8   DOUB Y N 16 
FOL C7  H7   SING N N 17 
FOL N8  C8A  SING Y N 18 
FOL C9  N10  SING N N 19 
FOL C9  H91  SING N N 20 
FOL C9  H92  SING N N 21 
FOL N10 C14  SING N N 22 
FOL N10 HN0  SING N N 23 
FOL C11 C12  DOUB Y N 24 
FOL C11 C16  SING Y N 25 
FOL C11 C    SING N N 26 
FOL C12 C13  SING Y N 27 
FOL C12 H12  SING N N 28 
FOL C13 C14  DOUB Y N 29 
FOL C13 H13  SING N N 30 
FOL C14 C15  SING Y N 31 
FOL C15 C16  DOUB Y N 32 
FOL C15 H15  SING N N 33 
FOL C16 H16  SING N N 34 
FOL C   O    DOUB N N 35 
FOL C   N    SING N N 36 
FOL N   CA   SING N N 37 
FOL N   HN   SING N N 38 
FOL CA  CB   SING N N 39 
FOL CA  CT   SING N N 40 
FOL CA  HA   SING N N 41 
FOL CB  CG   SING N N 42 
FOL CB  HB1  SING N N 43 
FOL CB  HB2  SING N N 44 
FOL CG  CD   SING N N 45 
FOL CG  HG1  SING N N 46 
FOL CG  HG2  SING N N 47 
FOL CD  OE1  DOUB N N 48 
FOL CD  OE2  SING N N 49 
FOL OE2 HOE2 SING N N 50 
FOL CT  O1   DOUB N N 51 
FOL CT  O2   SING N N 52 
FOL O2  HO2  SING N N 53 
NAP  PA   O1A   DOUB  N  N   1  
NAP  PA   O2A   SING  N  N   2  
NAP  PA   O5B   SING  N  N   3  
NAP  PA   O3    SING  N  N   4  
NAP  O2A  HOA2  SING  N  N   5  
NAP  O5B  C5B   SING  N  N   6  
NAP  C5B  C4B   SING  N  N   7  
NAP  C5B  H51A  SING  N  N   8  
NAP  C5B  H52A  SING  N  N   9  
NAP  C4B  O4B   SING  N  N  10  
NAP  C4B  C3B   SING  N  N  11  
NAP  C4B  H4B   SING  N  N  12  
NAP  O4B  C1B   SING  N  N  13  
NAP  C3B  O3B   SING  N  N  14  
NAP  C3B  C2B   SING  N  N  15  
NAP  C3B  H3B   SING  N  N  16  
NAP  O3B  HO3A  SING  N  N  17  
NAP  C2B  O2B   SING  N  N  18  
NAP  C2B  C1B   SING  N  N  19  
NAP  C2B  H2B   SING  N  N  20  
NAP  O2B  P2B   SING  N  N  21  
NAP  C1B  N9A   SING  N  N  22  
NAP  C1B  H1B   SING  N  N  23  
NAP  N9A  C8A   SING  Y  N  24  
NAP  N9A  C4A   SING  Y  N  25  
NAP  C8A  N7A   DOUB  Y  N  26  
NAP  C8A  H8A   SING  N  N  27  
NAP  N7A  C5A   SING  Y  N  28  
NAP  C5A  C6A   SING  Y  N  29  
NAP  C5A  C4A   DOUB  Y  N  30  
NAP  C6A  N6A   SING  N  N  31  
NAP  C6A  N1A   DOUB  Y  N  32  
NAP  N6A  H61A  SING  N  N  33  
NAP  N6A  H62A  SING  N  N  34  
NAP  N1A  C2A   SING  Y  N  35  
NAP  C2A  N3A   DOUB  Y  N  36  
NAP  C2A  H2A   SING  N  N  37  
NAP  N3A  C4A   SING  Y  N  38  
NAP  O3   PN    SING  N  N  39  
NAP  PN   O1N   DOUB  N  N  40  
NAP  PN   O2N   SING  N  N  41  
NAP  PN   O5D   SING  N  N  42  
NAP  O5D  C5D   SING  N  N  43  
NAP  C5D  C4D   SING  N  N  44  
NAP  C5D  H51N  SING  N  N  45  
NAP  C5D  H52N  SING  N  N  46  
NAP  C4D  O4D   SING  N  N  47  
NAP  C4D  C3D   SING  N  N  48  
NAP  C4D  H4D   SING  N  N  49  
NAP  O4D  C1D   SING  N  N  50  
NAP  C3D  O3D   SING  N  N  51  
NAP  C3D  C2D   SING  N  N  52  
NAP  C3D  H3D   SING  N  N  53  
NAP  O3D  HO3N  SING  N  N  54  
NAP  C2D  O2D   SING  N  N  55  
NAP  C2D  C1D   SING  N  N  56  
NAP  C2D  H2D   SING  N  N  57  
NAP  O2D  HO2N  SING  N  N  58  
NAP  C1D  N1N   SING  N  N  59  
NAP  C1D  H1D   SING  N  N  60  
NAP  N1N  C2N   SING  Y  N  61  
NAP  N1N  C6N   DOUB  Y  N  62  
NAP  C2N  C3N   DOUB  Y  N  63  
NAP  C2N  H2N   SING  N  N  64  
NAP  C3N  C7N   SING  N  N  65  
NAP  C3N  C4N   SING  Y  N  66  
NAP  C7N  O7N   DOUB  N  N  67  
NAP  C7N  N7N   SING  N  N  68  
NAP  N7N  H71N  SING  N  N  69  
NAP  N7N  H72N  SING  N  N  70  
NAP  C4N  C5N   DOUB  Y  N  71  
NAP  C4N  H4N   SING  N  N  72  
NAP  C5N  C6N   SING  Y  N  73  
NAP  C5N  H5N   SING  N  N  74  
NAP  C6N  H6N   SING  N  N  75  
NAP  P2B  O1X   DOUB  N  N  76  
NAP  P2B  O2X   SING  N  N  77  
NAP  P2B  O3X   SING  N  N  78  
NAP  O2X  HOP2  SING  N  N  79  
NAP  O3X  HOP3  SING  N  N  80
1CX   C1      C2    single        1.528 0.020
1CX   C2      C3    single        1.530 0.020
1CX   C2      C4    single        1.528 0.020
1CX   N6      C16   triple        1.133 0.020
1CX   C5      C4    single        1.526 0.020
1CX   C5      O1    single        1.400 0.020
1CX   C4      N1    single        1.452 0.020
1CX   N1      C6    single        1.453 0.020
1CX   C16     C15   single        1.527 0.020
1CX   C6      C9    aromatic      1.375 0.020
1CX   C6      N2    aromatic      1.324 0.020
1CX   C10     C9    aromatic      1.371 0.020
1CX   C10     C11   aromatic      1.366 0.020
1CX   C15     N5    aromatic      1.329 0.020
1CX   C15     C12   aromatic      1.366 0.020
1CX   C9      C8    aromatic      1.346 0.020
1CX   N5      N4    aromatic      1.387 0.020
1CX   N2      C7    aromatic      1.358 0.020
1CX   C11     C12   single        1.526 0.020
1CX   C11     N7    aromatic      1.346 0.020
1CX   C12     C13   aromatic      1.366 0.020
1CX   C8      N7    aromatic      1.379 0.020
1CX   C8      N3    aromatic      1.341 0.020
1CX   N4      C13   aromatic      1.329 0.020
1CX   N4      C14   single        1.451 0.020
1CX   C7      N3    aromatic      1.355 0.020
1CX   C3      H5    single        1.086 0.020
1CX   C3      H7    single        1.085 0.020
1CX   C3      H6    single        1.086 0.020
1CX   C14     H18   single        1.086 0.020
1CX   C14     H17   single        1.086 0.020
1CX   C14     H16   single        1.086 0.020
1CX   C1      H3    single        1.086 0.020
1CX   C1      H1    single        1.087 0.020
1CX   C1      H2    single        1.086 0.020
1CX   C10     H14   single        1.083 0.020
1CX   C13     H15   single        1.083 0.020
1CX   C2      H4    single        1.083 0.020
1CX   C4      H8    single        1.083 0.020
1CX   C5      H10   single        1.084 0.020
1CX   C5      H9    single        1.084 0.020
1CX   C7      H13   single        1.083 0.020
1CX   N1      H12   single        1.001 0.020
1CX   N7      H19   single        1.001 0.020
1CX   O1      H11   single        0.944 0.020
PEG C1 O1  SING N N 1  
PEG C1 C2  SING N N 2  
PEG C1 H11 SING N N 3  
PEG C1 H12 SING N N 4  
PEG O1 HO1 SING N N 5  
PEG C2 O2  SING N N 6  
PEG C2 H21 SING N N 7  
PEG C2 H22 SING N N 8  
PEG O2 C3  SING N N 9  
PEG C3 C4  SING N N 10 
PEG C3 H31 SING N N 11 
PEG C3 H32 SING N N 12 
PEG C4 O4  SING N N 13 
PEG C4 H41 SING N N 14 
PEG C4 H42 SING N N 15 
PEG O4 HO4 SING N N 16
ACT C   O   DOUB N N 1 
ACT C   OXT SING N N 2 
ACT C   CH3 SING N N 3 
ACT CH3 H1  SING N N 4 
ACT CH3 H2  SING N N 5 
ACT CH3 H3  SING N N 6"""

        residueSpecific_dict={}
        for line in extra_cif_restraints.split("\n"):
            entries = line.split()
            entry_resname, name1, possibleH_name = entries[:3]
            if possibleH_name[0]=="H":
                if entry_resname not in residueSpecific_dict:
                    residueSpecific_dict[entry_resname]={}
                assert possibleH_name not in residueSpecific_dict[entry_resname] 
                residueSpecific_dict[entry_resname][possibleH_name]=name1



        parent_name=None
        H_name = H_name.strip()
        preset_dict = dict(
            H = " N  ",
            H1 = " N  ",
            H2 = " N  ",
            H3 = " N  ",
            HA = " CA ",
            HB = " CB ",
        )
        if resname in residueSpecific_dict:
            preset_dict = preset_dict | residueSpecific_dict[resname]
        # determine parent name
        if H_name in preset_dict:
            parent_name = preset_dict[H_name]
        else: # Guess the name based on pattern used in standard residues.
            identifier = H_name[1:]
            for k in nonH_fullname_list:
                if k.strip()[0] == "H":
                   raise Exception("nonH atom list contains an atom name starting with H!") 
                strip_digit=False
                if identifier[-1].isnumeric(): # This is very annoying
                    if not k.strip()[-1].isnumeric():
                        strip_digit=identifier[-1].isnumeric()
                    else:
                        strip_digit=identifier[-2].isnumeric()
                condition  = k[2:].strip()==identifier
                if strip_digit:
                    condition  = k[2:].strip()==identifier[:-1]
                if condition:
                    #print(H.name, identifier)
                    if parent_name is not None:
                        #if debug_none_return:
                        print(H_name, identifier)
                        print(preset_dict)
                        for k in nonH_fullname_list:
                            print(k,k[2:].strip())
                        assert False, f"{(resname,H_name,identifier,k[2:].strip(),strip_digit)} Ambiguous choice of H parents {parent_name} {k}"
                    parent_name = k
        if parent_name is None:
            if debug_none_return:
                print(H_name, identifier)
                for k in nonH_fullname_list:
                    print(k,k[2:].strip())
                assert False
        return parent_name

# Prints REMARK 290 symmetry records for a CRYST1 cell and space group (run with phenix.python).
REMARK290_FROM_CRYST1 = r"""
import sys
from cctbx import crystal
from scitbx import matrix
cs = crystal.symmetry(unit_cell=tuple(map(float, sys.argv[1:7])), space_group_symbol=sys.argv[7])
O = matrix.sqr(cs.unit_cell().orthogonalization_matrix())
print("REMARK 290 CRYSTALLOGRAPHIC SYMMETRY TRANSFORMATIONS")
print("REMARK 290 RELATED MOLECULES.")
for i, op in enumerate(cs.space_group().all_ops(), 1):
    R = O * matrix.sqr(op.r().as_double()) * O.inverse()
    t = O * matrix.col(op.t().as_double())
    for k in range(3):
        print("REMARK 290   SMTRY%d %3d %9.6f %9.6f %9.6f %14.5f" % (k + 1, i, R(k, 0), R(k, 1), R(k, 2), t[k]))
print("REMARK 290")
"""

def add_symmetry_records(pdb_file_path):
    '''
    Adds REMARK 290 symmetry records (which phenix.refine does not write) to the file,
    generated from its CRYST1 record with Phenix's cctbx.
    '''
    with open(pdb_file_path) as f:
        lines = f.readlines()
    cryst1 = next((i for i, l in enumerate(lines) if l.startswith("CRYST1")), None)
    assert cryst1 is not None, f"{pdb_file_path} has neither REMARK 290 symmetry records nor a CRYST1 record"
    c = lines[cryst1]
    cell = [c[6:15], c[15:24], c[24:33], c[33:40], c[40:47], c[47:54]]
    try:
        out = subprocess.run(["phenix.python", "-c", REMARK290_FROM_CRYST1, *cell, c[55:66].strip()],
                             capture_output=True, text=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError) as e:
        raise Exception(f"Could not make REMARK 290 symmetry records for {pdb_file_path} with phenix.python (is Phenix on your PATH?): {e}")
    print(f"Added REMARK 290 symmetry records to {pdb_file_path}, from its CRYST1 record")
    lines[cryst1:cryst1] = out.splitlines(keepends=True)
    with open(pdb_file_path, "w") as f:
        f.writelines(lines)

def parse_symmetries_from_pdb(pdb_file_path,return_remark_290_lines=False):
    '''
    Parses the symmetry transformations from the pdb file into ndarrays and adds each to the crystal.  
    No unit operations are performed.
    Also returns the parsed matrices. 
    '''
    at_SYMOP = False
    at_symmetry_xformations = False
    sym_factor = np.zeros((3,3))
    sym_trans = np.zeros((3))
    sym_labels = []
    sym_mtces_parsed = []
    remark_290_lines=[]        
    with open(pdb_file_path) as pdb_file:
        for line in pdb_file:
            if line.startswith("REMARK 290"):
                remark_290_lines.append(line)
            line = line.strip()
            # End data - Check if left section of data; flagged by the line containing solely "REMARK ###". 
            if len(line) <= 10: 
                if at_SYMOP:
                    at_SYMOP = False
                if at_symmetry_xformations: 
                    at_symmetry_xformations = False
            if line[0:4] == "ATOM":
                break
            # Symmetry operators (purely for terminal output - doesn't affect simulation)
            if at_SYMOP:
                sym_labels.append(line[17:21]+": ("+line[21:].strip()+")")
            # Add each symmetry to target
            if at_symmetry_xformations:
                entries = line.split()[2:]
                x = int(entries[0][-1]) - 1  
                entries = [float(f) for f in entries[2:]]
                # x/y index rows/cols
                for y, element in enumerate(entries[:-1]):
                    sym_factor[x,y] = element
                sym_trans[x] = entries[-1]
                if x == 2:
                    sym_mtces_parsed.append((sym_factor.copy(),sym_trans.copy()))


            # symmetry matrices
            if line == "REMARK 290 RELATED MOLECULES.":
                at_symmetry_xformations = True
    if len(sym_mtces_parsed)==0:
        assert not any("SMTRY" in l for l in remark_290_lines), f"Could not parse Remark 290 symmetries from {pdb_file_path}"
        add_symmetry_records(pdb_file_path)
        return parse_symmetries_from_pdb(pdb_file_path,return_remark_290_lines)
    if return_remark_290_lines:
        return sym_mtces_parsed, remark_290_lines
    else:
        return sym_mtces_parsed


def get_supercell_symmetries(pdb_file_path,symmetry_factor,symmetry_translation,supercell_scale=3):
    '''
    Takes in the symmetry factor and translation of the unit cell, and translates them across each unit cell
    TODO XXX EXTREMELY INEFFICIENT. Should not be doing this
    Triclinic only
    '''

    def get_triclinic_basis(primitive_angles): # angles in degrees
        A,B,C = np.deg2rad(primitive_angles)

        c_1 =  np.cos(B)
        c_2 = (np.cos(A)-np.cos(B)*np.cos(C))/np.sin(C)
        c_3 = np.sqrt(1-c_1**2-c_2**2)

        return np.array(
            [[1,0,0],
            [np.cos(C),np.sin(C),0],
            [c_1,c_2,c_3]]
        )


    with open(pdb_file_path) as f:
        for line in f:
            if line[0:6] == "CRYST1":
                entries = line.split()[1:]
                cell_dim = np.array([float(a) for a in entries[0:3]])
                cell_angles = np.array([float(a) for a in entries[3:6]])
                break





    orthogonal = np.all(cell_angles==90)


    # Generate the coordinates of the cube (performance: defining scaling matrix/cube coords outside of here would be more efficient). But only runs once  \_( '_')_/ ¯\_(ツ)_/¯.
    x, y, z= np.meshgrid(np.arange(0, supercell_scale), np.arange(0, supercell_scale), np.arange(0, supercell_scale))
    cube_coords = np.stack([ x.flatten(), y.flatten(), z.flatten()], axis = -1)
    # Construct the cube by adding the "unit cell translation" to the symmetry translation. 
    # (e.g. if crystal is centred on origin, in fractional crystallographic coordinates the index of the unit cell is equal to the unit cell's translation from the origin.) 
    

    if not orthogonal:
        a = get_triclinic_basis(cell_angles)
        
    symmetries = []
    for coord in cube_coords:
        if orthogonal:
            translation = coord*cell_dim + symmetry_translation
        else:
            coord_scaled = (coord*cell_dim)@a
            assert(coord.shape == (3,))
            translation = coord_scaled + symmetry_translation

        symmetries.append((symmetry_factor,translation))

    return symmetries


def get_sym_xfmed_point(R,symmetry):
    sym_rot, sym_trans = symmetry
    return (sym_rot @ R.T).T+ sym_trans

def two_key_read(dict_obj,dict_name,key1,key2):
    try: 
        return dict_obj[key1][key2]
    except:
        if key1 not in dict_obj:
            exception = f"{key1} not in {dict_name}"
            for k in dict_obj:
                print(k)
        else:
            exception = f"{key2} not in {dict_name}[{key1}]"
            for k in dict_obj[key1]:
                print(k)
        raise Exception(exception)
    


def relabel_ring(pdb_path):

    def sqrdist(a:Atom,b:Atom):
            #print(a_shifted,b_shifted)
            return np.sum((a.get_coord()-b.get_coord())**2)

    # TODO do with NQH?

    struct = PDBParser().get_structure("struct",pdb_path)
    # Finds labels such that RMSD for the two groups is as low as possible
    indistinguish_dict = {"CD1":"CD", 
                          "CD2":"CD",
                          "CE1":"CE",
                          "CE2":"CE"}
    
    anchors={"CD1":"CE1", "CD2":"CE2"}
    riding_hydrogens={"CD1":"HD1", "CD2":"HD2","CE1":"HE1", "CE2":"HE2"}
    original_label_dict={}
    ring_relabel_dict:dict[int,str]={}
    total_sd_original=0
    total_sd_after=0

    def angle(a,b,c):
        v1 = a - b
        v2 = c - b
        def unit_vector(vector):
            return vector / np.linalg.norm(vector)
        v1_u = unit_vector(v1)
        v2_u = unit_vector(v2)
        return np.arccos(np.dot(v1_u, v2_u))*180/np.pi

    for residue in [res for res in struct.get_residues() if res.get_resname() in ["TYR","PHE"]]:
        ring_group_dict = {key:[] for key in ["CD","CE"]}
        avg_CG_coord=None
        #CG_coords={}
        hydrogen_sn_dict={}
        for Datom in residue.get_atoms():
            for atom in Datom:
                name = atom.get_name()
                if name in indistinguish_dict:
                    ring_group_dict[indistinguish_dict[name]].append(atom)
                    original_label_dict[atom.get_serial_number()]=name
                elif name in riding_hydrogens.values():
                    if name not in hydrogen_sn_dict:
                        hydrogen_sn_dict[name]={}
                    hydrogen_sn_dict[name][atom.get_altloc()]=atom.get_serial_number()
            if Datom.get_name()=="CG":
                avg_CG_coord=np.mean([a.get_coord() for a in Datom],axis=0)
                #CG_coords[atom.get_altloc()]=atom.get_coord()
        anchor_vals={"CD1":None,"CD2":None}; groups=["CD","CE"]
        for group_kind in groups:
            atoms=ring_group_dict[group_kind]
            group_names= [key for key in indistinguish_dict if indistinguish_dict[key]==group_kind]
            assert len(group_names)==2

            #grouping_options:itertools.combinations[tuple[list[Atom],list[Atom]]] = itertools.combinations(atoms, int(len(atoms)/2))


            # for all 2 element combinations of set
            grouping_options=[]
            for perm in itertools.combinations(atoms,int(len(atoms)/2)):
                pair = (perm,tuple([a for a in atoms if a not in perm]))
                # need same number of altlocs in each.
                altlocs_a,altlocs_b = [a.get_altloc() for a in pair[0]], [b.get_altloc() for b in pair[1]]
                if set(altlocs_a)!=set(altlocs_b):
                    continue
                pair = set(pair)
                if pair not in grouping_options:
                    grouping_options.append(pair)

            #print(atoms)
            assert len(grouping_options)>0

    
            best_option:tuple[list[Atom],list[Atom]] = None
            lowest_sd=np.inf
            best_means=None
            for a,b in grouping_options:
                deviations=[]
                means=[]
                for g in a,b:
                    mean = np.mean([atom.get_coord() for atom in g],axis=0)
                    # if residue.get_id()[1]==47:
                    #     print([(atom.get_name(),atom.get_coord()) for atom in g] )
                    #     print(mean)
                    deviations.extend([atom.get_coord()-mean for atom in g])
                    means.append(mean)
                rmsd = np.sqrt(np.mean([np.sum(dev**2) for dev in deviations]))
                # if residue.get_id()[1]==47:
                #     print(rmsd)
                if rmsd < lowest_sd:
                    lowest_sd=rmsd
                    best_option=(a,b)
                    best_means=means
                if len(set([atom.get_name() for atom in a]))==1:
                    assert len(set([atom.get_name() for atom in b]))==1
                    original_sd=rmsd
            assert best_option is not None, grouping_options

            need_anchor=False
            for group_name, mean in zip(group_names,best_means):
                #print(group_name)
                if group_name in anchor_vals:
                    anchor_vals[group_name]=mean
                else:
                    need_anchor=True
                    assert np.all([v is not None for v in anchor_vals.values()])
                #print(anchor_vals)
            anchor_names = list(anchor_vals)
            final_names_dict={group_names[i]: best_option[i] for i in range(2) }
            if need_anchor:
                order_a = (anchor_names,{anchor_names[0]:best_means[0],anchor_names[1]:(best_means[1])})
                order_b = (list(reversed(anchor_names)),{anchor_names[1]:best_means[0],anchor_names[0]:(best_means[1])})
                
                best=np.inf
                angles=[]
                ideal_angle=180
                for i, (mod_anchor_names, mean_dict) in enumerate((order_a,order_b)):
                    for j, (anchor_name, mean) in enumerate(mean_dict.items()):
                        angles.append(angle(mean,anchor_vals[anchor_name],avg_CG_coord))
                        deviations.append(angles[-1]-ideal_angle)
                        # if residue.get_id()[1]==15:
                        #     print(np.sqrt(np.sum((mean-anchor_vals[anchor_name])**2)),np.sqrt(np.sum((avg_CG_coord-anchor_vals[anchor_name])**2)))
                        #     print(anchor_name,best_option[j],mean,angles[-1])
                        #     print(mean,anchor_vals[anchor_name],avg_CG_coord)
                    rmsd = np.sqrt(np.mean([np.sum(dev**2) for dev in deviations]))
                    if rmsd<best:
                        best=rmsd
                        final_names_dict = {anchors[n]:g for n,g in zip(mod_anchor_names,best_option)}
            # if residue.get_id()[1]==47:
            #     print(final_names_dict)
            # TODO CD2 and CE2 correspond to covalent bond. So should decide whether label is 1 or 2 
            
            
            assert len(final_names_dict)==len(best_option)
            for new_atom_name, atoms in final_names_dict.items():
                for atom in atoms:
                    assert atom.get_serial_number() not in ring_relabel_dict
                    ring_relabel_dict[atom.get_serial_number()]=new_atom_name
                    for hydrogen_name in hydrogen_sn_dict:
                        for hydrogen_altloc, hydrogen_sn in hydrogen_sn_dict[hydrogen_name].items():
                            if riding_hydrogens[atom.get_name()]==hydrogen_name and hydrogen_altloc==atom.get_altloc():
                                ring_relabel_dict[hydrogen_sn]=riding_hydrogens[new_atom_name]

            total_sd_original+=original_sd 
            total_sd_after+=lowest_sd

    #print(original_label_dict)
    #print(ring_relabel_dict)
    print(f"{total_sd_original:.2f}>>{total_sd_after:.2f}")
    return ring_relabel_dict
    

def prepare_pdb(pdb_path,out_path,sep_chain_format=False,altloc_from_chain_fix=False,ring_name_grouping=False,altlocs_allowed=None,
                even_split_protein_occupancies=False,allow_no_altloc=False,treat_solvent_identically_to_protein=False,
                single_altloc_solvent=False,no_altloc_solvent_to_random_altloc=False,keep_anisou=True):
        # Gets into format we expect. !!!!!!Assumes single chain!!!!!
        # Relabels ring atoms CE1/CE2, CD1/CD2 so that all with same label are closest         
        def replace_occupancy(line,occ):
            occ=f"{occ:.3f}"
            occ = ' '*(6-len(occ))+occ
            return line[:54] + occ + line[60:]
        def replace_chain(line,chain_id):
            chain_id = str(chain_id)
            assert len(chain_id)==1
            return line[:21]+chain_id+line[22:]
        def replace_serial_num(line,serial_num):
            serial_num = str(serial_num)
            serial_num = ' '*(5-len(serial_num))+serial_num
            return line[:6]+serial_num+line[11:]
        def replace_altloc(line,altloc):
            return line[:16]+altloc+line[17:]
        def replace_res_num(line,res_num):
            res_num = str(res_num)
            res_num = ' '*(4-len(res_num))+res_num
            return line[:22]+res_num+line[26:]
        def replace_name(line,name):
            if len(name)==3:
                name = ' '+name
            elif len(name)==2:
                name = ' '+name+' '
            elif len(name)==1:
                name = ' '+name+'  '
            else:
                assert len(name)==4
            return line[:12]+name+line[16:]
            
        
        if ring_name_grouping:
            ring_relabel_dict = relabel_ring(pdb_path)

        def anisou_entry_key(resnum,altloc,name):
            return "_".join((str(resnum),altloc,name))
        protein_altlocs = []
        with open(pdb_path) as I:
            max_resnum=0
            last_resname=""
            start_lines = []
            solvent_lines=[]
            end_lines = []
            atom_dict:dict[str,dict[str,dict[str,str]]] = {}   # non-solvent atoms
            last_chain=None
            solvent_res_names=WATER_RESNAMES
            if treat_solvent_identically_to_protein:
                solvent_res_names=[]
            solvent_chain_id = "z"
            warned_collapse=False
            gap_shift=0

            
            anisou_lines={}
            solvent_anisou_lines={}
            for line in I:
                if line.startswith("ANISOU") and keep_anisou:
                    if altlocs_allowed is not None and line[16] not in altlocs_allowed:
                        continue
                    # Now asssuming that the previous line was not ignored.
                    resname=line[17:20]
                    resnum,altloc,name = last_entry.split("_")
                    line = replace_res_num(line,resnum)
                    line = replace_name(line,name)
                    line = replace_altloc(line,altloc)
                    if resname in solvent_res_names:
                        assert last_entry not in solvent_anisou_lines
                        solvent_anisou_lines[last_entry]=replace_chain(line,solvent_chain_id)
                    else:
                        assert last_entry not in anisou_lines
                        anisou_lines[last_entry]=line
                    continue
                if line.startswith("TER") or line.startswith("ANISOU"):
                    continue
                start_strs_considered = ["ATOM","HETATM"]
                for s in start_strs_considered:
                    if line.startswith(s):
                        break
                else: # Not modifying
                    if len(atom_dict)==0:
                        start_lines+=line
                    else:
                        end_lines += line
                    continue

                # Modifying
                name = line[12:16].strip()
                altloc = line[16]
                resname = line[17:20]
                space = line[20]
                chain = line[21]
                resnum = int(line[22:26])

                resnum=resnum-gap_shift
                if ((resnum != max_resnum+1) and (resname != last_resname)) or resnum!=max_resnum:
                    added_shift=resnum-max_resnum-1
                    gap_shift+=added_shift
                    resnum=resnum-added_shift
                last_resname=resname

                line = replace_name(line, name) # Correct any incorrect name white spacing
                line = replace_res_num(line, resnum)
                max_resnum=max(resnum,max_resnum)

                if ring_name_grouping:
                    if resname in ["TYR","PHE"] and name in ["CD1","CD2","CE1","CE2","HD1","HD2","HE1","HE2"]:
                        original_serial_num=int(line[6:11])
                        name = ring_relabel_dict[original_serial_num]
                        line = replace_name(line,name)
                if altloc == ' ' and altloc_from_chain_fix:
                    altloc = chain
                    line = replace_altloc(line,altloc)
                if resname in solvent_res_names:
                    if altlocs_allowed is not None and altloc not in altlocs_allowed:
                        continue
                    last_entry = anisou_entry_key(resnum,altloc,name)
                    solvent_lines.append(replace_chain(line,solvent_chain_id))
                    continue
                
                # Non-solvent atoms                
                assert len(end_lines)==0
                if not sep_chain_format and not warned_collapse and chain != last_chain and last_chain is not None:
                    print("Warning: Multiple chains detected. Collapsing chains into single chain")
                    warned_collapse=True
                if resnum not in atom_dict:
                    atom_dict[resnum] = {}


                if not allow_no_altloc:
                    assert (altloc != ' '), line 



                if altloc not in atom_dict[resnum]:
                    atom_dict[resnum][altloc] = {}
                    
                    if altloc not in protein_altlocs:
                        protein_altlocs.append(altloc) 
                
                if altlocs_allowed is not None and altloc not in altlocs_allowed:
                    continue
                
                atom_dict[resnum][altloc][name]=line  
                last_entry = anisou_entry_key(resnum,altloc,name)
                last_chain = chain
                continue
                    
        n=0
        # Add non-solvent atoms
        chain_dict={}
        for res_atom_dict in atom_dict.values(): # iterate through the dictionary of each residue number
            for altloc, altloc_atom_dict in res_atom_dict.items():
                if sep_chain_format:
                    protein_chain_id=altloc
                else:
                    protein_chain_id="A"
                for atom_name, line in altloc_atom_dict.items():
                    num_altlocs_for_atom = len([ alt for alt in res_atom_dict if atom_name in res_atom_dict[alt] ])
                    n+=1
                    modified_line = line
                    if even_split_protein_occupancies:
                        modified_line = replace_occupancy(modified_line,
                            1/num_altlocs_for_atom) # Set occupancies to all be same
                    modified_line = replace_chain(modified_line,protein_chain_id)
                    modified_line = replace_serial_num(modified_line,n)
                    if protein_chain_id not in chain_dict:
                        chain_dict[protein_chain_id]=[]
                    chain_dict[protein_chain_id].append(modified_line)
        # This is necessary because lines for each chain need to be contiguous in the file
        for _, lines in chain_dict.items():
            for modified_line in lines:
                start_lines.append(modified_line)

                name = modified_line[12:16].strip()
                altloc = modified_line[16]
                resnum = int(modified_line[22:26])
                anisou_line = anisou_lines.get(anisou_entry_key(resnum,altloc,name)) 
                if anisou_line is not None:
                    anisou_line=replace_chain(anisou_line,modified_line[21])
                    anisou_line=replace_serial_num(anisou_line,modified_line[6:11])
                    start_lines.append(anisou_line)

        # Make sure waters don't share residue numbers with protein
        # min_solvent_resnum=99999999
        # for line in solvent_lines:
        #     solvent_resnum=int(line[22:26])
        #     min_solvent_resnum = min(solvent_resnum,min_solvent_resnum)
        #shift = max_resnum-min_solvent_resnum + 1
        #new_solvent_resnum_dict = {}
        if "X" in protein_altlocs:
            print("Warning: X in protein altlocs.")
        for line in solvent_lines:
            n+=1
            #solvent_resnum=int(line[22:26])
            # In case of gaps...
            #if solvent_resnum not in new_solvent_resnum_dict:
                # if (solvent_resnum+shift)-max_resnum > 1:
                #     shift = max_resnum-solvent_resnum + 1 
                # elif (solvent_resnum+shift)-max_resnum < 0:
                #     print(f"Warning, are solvent res nums out of order? {max_resnum,solvent_resnum,shift, min_solvent_resnum, max_resnum, out_path}")
                # max_resnum = shift+solvent_resnum
                #new_solvent_resnum_dict[solvent_resnum]=max_resnum

            name = line[12:16].strip()
            altloc = line[16]
            resnum = int(line[22:26])
            anisou_line = solvent_anisou_lines.get(anisou_entry_key(resnum,altloc,name)) 

            #modified_line = replace_res_num(line,new_solvent_resnum_dict[solvent_resnum])
            modified_line = replace_serial_num(line,n)
            modified_line = replace_name(modified_line,name)
            if single_altloc_solvent: # What is this?
                if "last_resnum" not in vars():
                    last_resnum =max(resnum for resnum in atom_dict) 
                last_resnum +=1 
                resnum=last_resnum
                modified_line=replace_res_num(modified_line,last_resnum)
            if altloc==' ' and no_altloc_solvent_to_random_altloc:
                modified_line=replace_altloc(modified_line,np.random.choice(protein_altlocs))
                altloc=modified_line[16]

            if not allow_no_altloc:
                assert (altloc != ' '), line 
            start_lines.append(modified_line)

            if anisou_line is not None:
                anisou_line=replace_res_num(anisou_line,resnum)
                anisou_line=replace_altloc(anisou_line,altloc)
                anisou_line=replace_serial_num(anisou_line,n)
                start_lines.append(anisou_line)


        
        if os.path.dirname(out_path)!='':
            os.makedirs(os.path.dirname(out_path),exist_ok=True)
        with open(out_path,'w') as O:
            O.writelines(start_lines+end_lines)


def get_altlocs_from_pdb(pdb_path):
            
        protein_altlocs = []
        solvent_altlocs = []
        with open(pdb_path) as I:
            solvent_res_names=SOLVENT_RESNAMES

            for line in I:
                if line.startswith("TER") or line.startswith("ANISOU"):
                    continue
                start_strs_considered = ["ATOM","HETATM"]
                for s in start_strs_considered:
                    if line.startswith(s):
                        break
                else: 
                    continue 

                # Atom entries
                altloc = line[16]
                resname = line[17:20]
                if resname in solvent_res_names:
                    if altloc not in solvent_altlocs:
                        solvent_altlocs.append(altloc) 
                    continue
                
                # Non-solvent atoms
                
                assert (altloc != ' '), line 


                if altloc not in protein_altlocs:
                    protein_altlocs.append(altloc) 

        return set(protein_altlocs),set(solvent_altlocs)
class PDB_Atom_Entry:
    # Functions return atom entry with changes applied. Does not change in place 
    def __init__(self,atom_entry:str):
        self.valid=False
        self.is_anisou_record=False
        self.atom_entry=atom_entry
        if atom_entry.startswith("ANISOU"):
            self.is_anisou_record=True
            return
        valid_record_types=["ATOM","HETATM"]
        if np.any([atom_entry.startswith(k) for k in valid_record_types]):
            self.valid=True
            self.res_name = atom_entry[17:20]
            self.atom_name_unstripped = atom_entry[12:16] 
            self.atom_name=self.atom_name_unstripped.strip()
            self.altloc=atom_entry[16] # i.e. `from_altloc`
            self.res_num =atom_entry[22:26].strip()
            self.coord=np.array([float(atom_entry[i:j]) for (i,j) in ((30,38),(38,46),(46,54))])
    def is_water(self):
        return self.res_name in WATER_RESNAMES
    # def new_altloc(self,new_altloc:str):
    #     return self.atom_entry[:16]+new_altloc+self.atom_entry[17:]
    
    # def new_coord(self,new_coord):
    #     coord_str = ''.join([f"{v:8.4f}"for v in new_coord])
    #     return self.atom_entry[:30]  + coord_str + self.atom_entry[54:] 
    def new_line(self,new_altloc=None,new_coord=None):
        new_altloc = new_altloc if new_altloc is not None else self.atom_entry[16:17]
        coord_str = ''.join([f"{v:8.3f}"for v in new_coord]) if new_coord is not None else self.atom_entry[30:54]
        return self.atom_entry[:16]+new_altloc+self.atom_entry[17:30]+coord_str+self.atom_entry[54:]
        

def reduce_H(pdb_file):
    out_file=pdb_file[:-4]+"_Hadded.pdb"
    args=["phenix.reduce", pdb_file]
    print (f"|+ Running: {' '.join(args)}")
    with open(out_file,"w+") as f:
        subprocess.call(args,stdout=f,stderr=subprocess.DEVNULL)

    return out_file


# TODO Very fragile implementation
# TODO check I didn't miss any... I'm lazy and did it by eye.
def is_rotable_H(name,resname):
    N = (1,2,3)
    rotable_dict={
        # Methyl group
        "ALA":[f"HB{x}" for x in N],
        "VAL":[f"HG1{x}" for x in N]+[f"HG2{x}" for x in N],
        "LEU":[f"HD1{x}" for x in N]+[f"HD2{x}" for x in N],
        "ILE":[f"HD1{x}" for x in N]+[f"HG2{x}" for x in N],
        "THR":[f"HG2{x}" for x in N],
        "MET":[f"HE{x}" for x in N],
        # Ammonium group
        "LYS":[f"HZ{x}" for x in N], 
        # Methylene group
        "GLN":[f"HE2{x}" for x in (1,2)], 
        "ASN":[f"HD2{x}" for x in (1,2)], 
        "ARG":[f"HH12{x}" for x in (1,2)] + [f"HH22{x}" for x in (1,2)], 
    }
    if resname not in rotable_dict:
        return False
    return name in rotable_dict[resname]


_GLOBAL_START_TIME_POINT:float=None
def start_timer():
    global _GLOBAL_START_TIME_POINT
    _GLOBAL_START_TIME_POINT=time()
def end_timer(operation_name:str,clear_timer=True):
    global _GLOBAL_START_TIME_POINT
    if _GLOBAL_START_TIME_POINT is None:
        print(f"Error, timer not set when calling end_timer (operation name: {operation_name})")
        return
    time_taken = time()-_GLOBAL_START_TIME_POINT
    print(f"Time for {operation_name}: {int(time_taken/60)} m {int(time_taken%60)} s")
    if clear_timer:
        _GLOBAL_START_TIME_POINT=None

# %%
