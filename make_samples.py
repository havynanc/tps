import os
import subprocess

homedirs = {'dy_24': '/store/user/hancelin/new_tflayer_stubs_final/DYToLL_M-50_TuneCP5_14TeV-pythia8/PHASEII_DY200_24/261129_192408/',
            'jpsi_24': '/store/user/hancelin/new_tflayer_stubs_final/JPsiToMuMu_Pt-0To100-pythia8-gun/PHASEII_Jpsi_24/261129_192559/',
            'jpsi_23': '/store/user/hancelin/new_tflayer_stubs_final/JPsiToMuMu_Pt-0to100_TuneCP5-pythia8-gun/PHASEII_Jpsi_23/261129_192523/',
            'gun_24': '/store/user/hancelin/new_tflayer_stubs_final/SingleMu_FlatPt-2to100/PHASEII_MuonGun_24/261129_192635/',
            'mb': '/store/user/hancelin/new_tflayer_stubs_final/MinBias_TuneCP5_14TeV-pythia8/PHASEII_MB200_23/261129_201207/'}

samples = open('samples.py', 'w')
for name, directory in homedirs.items():
    samples.write(f'{name}=[\n')
    subdirs = (os.popen(f'eos root://cmseos.fnal.gov ls {directory}').read()).split('\n')
    for subdir in subdirs:
        if subdir == '':
            continue
        datafiles = (os.popen(f'eos root://cmseos.fnal.gov ls {directory + subdir}').read()).split('\n')
        for i, datafile in enumerate(datafiles):
            if datafile == '':
                continue
            samples.write('\"' + directory + subdir + '/' + datafile + '\"')
            if i < len(datafiles)-1:
                samples.write(',')
            samples.write('\n') 
    samples.write(']\n\n\n')
