import ROOT
import os
ROOT.gROOT.SetBatch(True)

eff_files = ['/uscms/home/hancelin/testing/CMSSW_14_1_0_pre3/src/gmtAnalysis_3param_dy_flip.root',
              'gmtAnalysis_3param_temp.root']
#rate_files = ['gmtAnalysis_3param_dy_284.root', 'gmtAnalysis_3param_dy_284.root']
rate_files = eff_files #placeholder when im not doing rates

labels = ['old', 'new']
colors = [600, 416+3]#, 632]
threshs = [0, 3, 10, 20]

eff_files = [ROOT.TFile(name) for name in eff_files]
rate_files = [ROOT.TFile(name) for name in rate_files]

outdir = 'plots'

os.mkdir(outdir)
os.chdir(outdir)

c = ROOT.TCanvas('canvas', 'canvastitle', 1200, 1200)
c.SetLeftMargin(0.12)
c.SetRightMargin(0.12)
c.SetBottomMargin(0.15)
#c.SetTopMargin(0.15)

#draw barrel, overlap, endcap efficiencies
regions = ['Barrel', 'Overlap', 'Endcap']
for region in regions:

    regionlabel = region[0]
    os.mkdir(region)
    os.chdir(region)
    
    for thresh in threshs:
        
        multigraph = ROOT.TMultiGraph(f'comparison{thresh}', f'{thresh} GeV threshold matching efficiency ({region})')
        if thresh == 0:
            multigraph.SetTitle(f'Total matching efficiency ({region})')
        
        '''
        #draw kmtf in red
        kmtf = eff_files[1].Get(f'kmtf_prompt_eff{regionlabel}_{thresh}')
        kmtf.SetLineColor(ROOT.TColor.GetColorTransparent(632, 1))
        kmtf.SetTitle('KMTF_prompt')
        multigraph.Add(kmtf)
        '''
    
        #draw remainders
        for eff_file, color, label in zip(eff_files, colors, labels):
            tps = eff_file.Get(f'tk_1st_eff{regionlabel}_{thresh}')
            tps.SetLineColor(ROOT.TColor.GetColorTransparent(color, 1))
            tps.SetLineWidth(5)
            tps.SetTitle('TPS ' + label)
            multigraph.Add(tps)
    
        #draw graph
        multigraph.Draw('AP')
        multigraph.GetXaxis().SetTitle('p_{T} (GeV)')
        multigraph.GetYaxis().SetTitle('Efficiency')
        multigraph.GetXaxis().SetRangeUser(0, 50)
        c.BuildLegend(0.55, 0.2, 0.85, 0.35)
        c.SaveAs(f'{thresh}.png')
        multigraph.GetXaxis().SetRangeUser(0, 20)
        c.SaveAs(f'zoom{thresh}.png')
    
    os.chdir('..')
    
#draw inclusive efficiencies
os.mkdir('inclusive')
os.chdir('inclusive')
    
for thresh in threshs:
    
    multigraph = ROOT.TMultiGraph(f'comparison{thresh}', f'{thresh} GeV threshold matching efficiency')
    if thresh == 0:
        multigraph.SetTitle('Total matching efficiency')
    
    '''
    #draw kmtf in red
    kmtf = eff_files[0].Get(f'kmtf_prompt_eff_{thresh}')
    kmtf.SetLineColor(ROOT.TColor.GetColorTransparent(632, 1))
    kmtf.SetTitle('KMTF_prompt (barrel only)')
    multigraph.Add(kmtf)
    '''

    #draw remainders
    for eff_file, color, label in zip(eff_files, colors, labels):
        tps = eff_file.Get(f'tk_1st_eff_{thresh}')
        tps.SetLineColor(ROOT.TColor.GetColorTransparent(color, 1))
        tps.SetTitle('TPS ' + label)
        tps.SetLineWidth(5)
        multigraph.Add(tps)

    #draw graph
    multigraph.Draw('AP')
    multigraph.GetXaxis().SetTitle('p_{T} (GeV)')
    multigraph.GetYaxis().SetTitle('Efficiency')
    multigraph.GetXaxis().SetRangeUser(0, 50)
    c.BuildLegend(0.55, 0.2, 0.85, 0.35)
    c.SaveAs(f'{thresh}.png')
    multigraph.GetXaxis().SetRangeUser(0, 20)
    c.SaveAs(f'zoom{thresh}.png')

os.chdir('..')

exit()
#now do rates
stack = ROOT.THStack('stack', f'Barrel rates')

'''
kmtf_rate = rate_files[0].Get('kmtf_prompt_rateBarrel')
kmtf_rate.SetLineColor(ROOT.TColor.GetColorTransparent(632, 1))
kmtf_rate.SetTitle('KMTF_prompt')
stack.Add(kmtf_rate)
'''

for (rate_file, color, label) in zip(rate_files, colors, labels):
    tps_rate = rate_file.Get('tk_1st_rateBarrel')
    tps_rate.SetLineColor(ROOT.TColor.GetColorTransparent(color, 1))
    tps_rate.SetTitle('TPS ' + label)
    tps_rate.SetLineWidth(5)
    stack.Add(tps_rate)

stack.Draw('nostack')
stack.GetXaxis().SetTitle('p_{T} (GeV)')
stack.GetYaxis().SetTitle('Rate (kHz)')
stack.GetXaxis().SetRangeUser(0, 50)
c.SetLogy()
c.BuildLegend(0.55, 0.7, 0.85, 0.85)
c.SaveAs('rates_barrel_50.png')
stack.GetXaxis().SetRangeUser(0, 20)
c.SaveAs('rates_barrel_20.png')


#now do rates inclusive
stack = ROOT.THStack('stack', f'Rates')

'''
kmtf_rate = rate_files[0].Get('kmtf_prompt_rate')
kmtf_rate.SetLineColor(ROOT.TColor.GetColorTransparent(632, 1))
kmtf_rate.SetTitle('KMTF_prompt (barrel only)')
stack.Add(kmtf_rate)
'''

for (rate_file, color, label) in zip(rate_files, colors, labels):
    tps_rate = rate_file.Get('tk_1st_rate')
    tps_rate.SetLineColor(ROOT.TColor.GetColorTransparent(color, 1))
    tps_rate.SetTitle('TPS ' + label)
    tps_rate.SetLineWidth(5)
    stack.Add(tps_rate)

stack.Draw('nostack')
stack.GetXaxis().SetTitle('p_{T} (GeV)')
stack.GetYaxis().SetTitle('Rate (kHz)')
stack.GetXaxis().SetRangeUser(0, 50)
c.SetLogy()
c.BuildLegend(0.55, 0.7, 0.85, 0.85)
c.SaveAs('rates_inclusive_50.png')
stack.GetXaxis().SetRangeUser(0, 20)
c.SaveAs('rates_inclusive_20.png')

