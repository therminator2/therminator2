#!python

import os
import random
import string
from shutil import copytree, copy, rmtree, move
from pathlib import Path

#----------------set input/output dirs here--------------#
unigendir="/lustre/hades/user/harabasz/unigen_new/UniGen-2.3_debian12/set.sh"
# full path of thisroot.sh itself; jobScript_SL.sh sources it as given
scriptdir = "/cvmfs/hadessoft.gsi.de/install/debian12/root-6.36.02/bin/thisroot.sh"

#whatsin="HubbDeltCaseA_0steps10_fixedPositionUpdate_Spectator_fm_32_JK_noRescale"
####whatsin="HubbDeltCaseB_50steps10_fixedPositionUpdate_spectatorAtRfixedIsospin_specExtrapolationTret_fm_32_JK_protons_req_110.9_Tf_0_manyspec_a"
#whatsin="HubbDeltCaseC_0steps10_fixedPositionUpdate_Spectator_fm_32_JK_protons_req_67.8_noRescale"

### This one was used before:
#whatsin="HubbDeltCaseB_1000steps01_protons_req_110.9_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLoghtCone_fixes_substeps_smoothed_Tf30_c"
#whatsin="HubbDeltCaseB_protons_req_110.9_fixedIndex"

whatsin="HubbDeltCaseA_1000steps01_protons_req_120.8_histsHamiltonian_exptrapFireball_useExtrapSpec_interpolationLoghtCone_fixes_substeps_smoothed_Tf30_c"

submissiondir="/lustre/hades/user/harabasz/submit/" + whatsin
tmpbase="/tmp/harabasz/" + ''.join(random.choices(string.ascii_uppercase + string.digits, k=16)) + "/"
tmpdir=tmpbase+whatsin
outputbase="/lustre/hades/user/harabasz/"
outputdir=outputbase+whatsin
jobarrayfile="jobarray.dat"
#
#--------------------------------------------------------#

def gen_primes():   #Sieve of Erastothenes
    D = {}
    q = 2
    
    while True:
        if q not in D:
            yield q
            D[q * q] = [q]
        else:
            for p in D[q]:
                D.setdefault(p + q, []).append(p)
            del D[q]
        
        q += 1

def replaceSR(hVal,eVal,dVal):
    fin = open("fomodel/SR_template", "rt")
    fout = open("fomodel/SR.ini", "wt")
    word = []

    for line in fin:
        if "HUBB" in line:
            fout.write(line.replace('HUBB', str(hVal)))
        elif "EPSI" in line:
            fout.write(line.replace('EPSI', str(eVal)))
        elif "DELT" in line:
            fout.write(line.replace('DELT', str(dVal)))
        elif "RadiusFile" in line:
            fout.write(line)
            word = line.split()
        else:
            fout.write(line)
    fin.close()
    fout.close()
    return word[2]  #returns radius file name

def replaceEV(sVal):
    fin = open("events_template", "rt")
    fout = open("events.ini", "wt")

    for line in fin:
        if "SEED" in line:
            fout.write(line.replace('SEED', str(sVal)))
        else:
            fout.write(line)
    fin.close()
    fout.close()

try:
    if os.path.exists(submissiondir):
        rmtree(submissiondir)
    os.mkdir(submissiondir)
    os.mkdir(tmpbase)
    os.mkdir(tmpdir)
    os.remove(jobarrayfile)
except Exception as e:
    print(e)
    
mygeneraotr = gen_primes()

file = open(jobarrayfile,"w")

#--------------change parameters here-------------------#

## # Case A
## #HubbList = [0.01]
## #epsilonList = [0.0]
## #deltalist = [0.2]
## # Case B
## #HubbList = [0.0225] # standard one
## HubbList = [0.0345] #test
## deltalist = [0.4]
## #epsilonList = [-0.6, -0.4, -0.2]
#### epsilonList = [0]
## #deltalist = [0]
## 
###
## #HubbList = [0, 0.0225]
## #HubbList = [0.01, 0.015, 0.0225]
## #epsilonList = [0.0, -0.3, -0.6]
## ### #deltalist = [0.4]
## #deltalist = [0.0, 0.2, 0.4]
## 
## # Case C
## #HubbList = [0.016]
## #epsilonList = [0.0]
## #epsilonList = [-0.6, -0.4, -0.2]
## #deltalist = [0.4]

#### # Try redoing minization when Coulomb is on
#### HubbList = [0.01, 0.015, 0.0225]
#### deltalist = [0.0, 0.2, 0.4]
#### #NoFiles = 1000
#### #NoFiles = 10
#### #NoFiles = 1

NoFiles = 100
# First part
#ParamList = [
#    { "Hubb" : 0.01, "epsilon" : 0, "delta" : 0.0 },
#    { "Hubb" : 0.01, "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.01, "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.015, "epsilon" : 0, "delta" : 0.0 },
#    { "Hubb" : 0.015, "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.015, "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.0 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.03, "epsilon" : 0, "delta" : 0.0 },
#    { "Hubb" : 0.03, "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.03, "epsilon" : 0, "delta" : 0.4 },
#]
# Second part
#ParamList = [
#    { "Hubb" : 0.03, "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.03, "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.03, "epsilon" : 0, "delta" : 0.6 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.6 },
#    { "Hubb" : 0.015, "epsilon" : 0, "delta" : 0.6 },
#    { "Hubb" : 0.03, "epsilon" : 0, "delta" : 0.8 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.8 },
#    { "Hubb" : 0.015, "epsilon" : 0, "delta" : 0.8 },
#]
# Repeat with spectator extrapolation
#ParamList = [
#    { "Hubb" : 0.03,   "epsilon" : -0.4, "delta" : 0.4 },
#    { "Hubb" : 0.0225, "epsilon" : -0.4, "delta" : 0.4 },
#    { "Hubb" : 0.015,  "epsilon" : -0.4, "delta" : 0.4 },
#    { "Hubb" : 0.03,   "epsilon" : -0.4, "delta" : 0.6 },
#    { "Hubb" : 0.0225, "epsilon" : -0.4, "delta" : 0.6 },
#    { "Hubb" : 0.015,  "epsilon" : -0.4, "delta" : 0.6 },
#    { "Hubb" : 0.03,   "epsilon" : -0.4, "delta" : 0.8 },
#    { "Hubb" : 0.0225, "epsilon" : -0.4, "delta" : 0.8 },
#    { "Hubb" : 0.015,  "epsilon" : -0.4, "delta" : 0.8 },
#]
# Third part
#ParamList = [
#     { "Hubb" : 0.03,   "epsilon" : 0, "delta" : 1.0 },
#     { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 1.0 },
#     { "Hubb" : 0.015,  "epsilon" : 0, "delta" : 1.0 },
#     { "Hubb" : 0.03,   "epsilon" : 0, "delta" : 1.2 },
#     { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 1.2 },
#     { "Hubb" : 0.015,  "epsilon" : 0, "delta" : 1.2 },
#]
# With different Tf
# ParamList = [
#    { "Hubb" : 0.0375, "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.03,   "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.015,  "epsilon" : 0, "delta" : 0.2 },
#    { "Hubb" : 0.0375, "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.03,   "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.015,  "epsilon" : 0, "delta" : 0.4 },
#    { "Hubb" : 0.0375, "epsilon" : 0, "delta" : 0.6 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.6 },
#    { "Hubb" : 0.015,  "epsilon" : 0, "delta" : 0.6 },
#    { "Hubb" : 0.03,   "epsilon" : 0, "delta" : 0.8 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 0.8 },
#    { "Hubb" : 0.015,  "epsilon" : 0, "delta" : 0.8 },
#    { "Hubb" : 0.03,   "epsilon" : 0, "delta" : 1.0 },
#    { "Hubb" : 0.0225, "epsilon" : 0, "delta" : 1.0 },
#    { "Hubb" : 0.015,  "epsilon" : 0, "delta" : 1.0 },
#]
# Epslion dependence
#ParamList = [
#    { "Hubb" : 0.0225, "epsilon" : -0.2, "delta" : 0.4 },
#    { "Hubb" : 0.0225, "epsilon" : -0.4, "delta" : 0.4 },
#    { "Hubb" : 0.0225, "epsilon" : -0.6, "delta" : 0.4 },
#    { "Hubb" : 0.0225, "epsilon" : -0.8, "delta" : 0.4 },
#]
# Case A
ParamList = [
#    { "Hubb" : 0.010, "epsilon" : 0.0, "delta" : 0.2 },
#    { "Hubb" : 0.015, "epsilon" : 0.0, "delta" : 0.2 },
#    { "Hubb" : 0.020, "epsilon" : 0.0, "delta" : 0.2 },
#    { "Hubb" : 0.010, "epsilon" : 0.0, "delta" : 0.4 },
#    { "Hubb" : 0.015, "epsilon" : 0.0, "delta" : 0.4 },
#    { "Hubb" : 0.020, "epsilon" : 0.0, "delta" : 0.4 },
#    { "Hubb" : 0.010, "epsilon" : 0.0, "delta" : 0.6 },
#    { "Hubb" : 0.015, "epsilon" : 0.0, "delta" : 0.6 },
#    { "Hubb" : 0.020, "epsilon" : 0.0, "delta" : 0.6 },
    { "Hubb" : 0.010, "epsilon" : 0.0, "delta" : 0.3 },
    { "Hubb" : 0.015, "epsilon" : 0.0, "delta" : 0.3 },
    { "Hubb" : 0.020, "epsilon" : 0.0, "delta" : 0.3 },
    { "Hubb" : 0.0125, "epsilon" : 0.0, "delta" : 0.2 },
    { "Hubb" : 0.0125, "epsilon" : 0.0, "delta" : 0.3 },
    { "Hubb" : 0.0125, "epsilon" : 0.0, "delta" : 0.4 },
]

#-------------------------------------------------------#

for params in ParamList:
    Hubb = params["Hubb"]
    epsilon = params["epsilon"]
    delta = params["delta"]
    for i,prime in enumerate(mygeneraotr):
        if i > NoFiles-1:
            break
        newH = str(Hubb*1000)
        newH = newH.replace('.','')
        newE = abs(int(epsilon*11)) #one would think that using *10 instead would do the trick... but it just won't cut it for some reason
        newD = int(delta*11)
        dir = "{}/H{}_E{}_D{}_file{}".format(tmpdir,newH,newE,newD,i+1)
        finaldir = "{}/H{}_E{}_D{}_file{}".format(outputdir,newH,newE,newD,i+1)
        print(dir)
        
        try:
            os.mkdir(dir)
            os.mkdir(dir + "/fomodel")
            os.mkdir(dir + "/share")
            copy("therm2_events",dir)
            radiusFile = replaceSR(Hubb,epsilon,delta)
            replaceEV(prime)
            print("Hubble: " + str(Hubb) + "\t Epsilon: " + str(epsilon) + "\t Delta: " + str(delta) + "\t Seed: " + str(prime))
            copy("events.ini",dir)
            copy(radiusFile,dir)
            copy("fomodel/SR.ini",dir + "/fomodel")
            copy("share/particles.data",dir + "/share")
            copy("share/decays.data",dir + "/share")
            file.write(f"{unigendir} {scriptdir} {finaldir}\n")
        except Exception as e:
            print(e)
                
file.close()
copy(jobarrayfile, submissiondir)
copy("jobScript_SL.sh", submissiondir)
copy("wrap.sh",submissiondir)
chmod_command = "chmod 777 " + submissiondir + "/jobScript_SL.sh"
print(chmod_command)
os.system(chmod_command)

#arrElem = NoFiles * len(HubbList) * len(epsilonList) * len(deltalist)
arrElem = NoFiles * len(ParamList)
print("Moving from the temporary folder to the output...")

basepath = Path(outputbase)
if basepath.is_dir():
    print("Base path exists and is a directory!")
    for file_path in Path(tmpdir).glob("*"):
        move(file_path, outputbase+whatsin )
else:
    print("Base path does not exist (or is a file).")
    move(tmpdir, outputbase)

print("Done")
try:
    os.makedirs(outputdir+"/out", exist_ok=True)
except Exception as e:
    print(e)

# wrap.sh starts the Debian 10 container; at GSI, jobs submitted from the Debian 12
# container already run in that image, so the job script is started directly
#command="sbatch --array=1-{3} --mem=2000 --time=0-48:00:00 --partition=long -D {0}  --output={1}/out/slurm-%A_%a.out -- {0}/wrap.sh {0}/jobScript_SL.sh {0}/jobarray.dat {1} {2}".format(submissiondir,outputdir,scriptdir,arrElem)
command="sbatch --array=1-{3} --mem=2000 --time=0-24:00:00 --partition=long -D {0}  --output={1}/out/slurm-%A_%a.out -- {0}/jobScript_SL.sh {0}/jobarray.dat {1} {2}".format(submissiondir,outputdir,scriptdir,arrElem)
#command="sbatch --array=1-{3} --mem=2000 --time=0-2:00:00 --partition=long -D {0}  --output={1}/out/slurm-%A_%a.out -- {0}/jobScript_SL.sh {0}/jobarray.dat {1} {2}".format(submissiondir,outputdir,scriptdir,arrElem)
print(command)
os.system(command)

