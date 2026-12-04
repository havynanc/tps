import ROOT
import os
ROOT.gROOT.SetBatch(True)

#eff_files = ['/uscms/home/hancelin/testing/CMSSW_14_1_0_pre3/src/gmtAnalysis_3param_dy_flip.root', 'gmtAnalysis_gmt2.root']
#rate_files = ['/uscms/home/hancelin/testing/CMSSW_14_1_0_pre3/src/gmtAnalysis_3param_mb_284.root', 'gmtAnalysis_gmt2_mb.root']
eff_files = ['gmtAnalysis_gmt2.root', 'gmtAnalysis_gmt3_dy.root']
rate_files = ['gmtAnalysis_gmt2_mb.root', 'gmtAnalysis_gmt3_mb.root']


#rate_files = eff_files #placeholder when im not doing rates

labels = ['new', 'newer']
colors = [600, 416+3]#, 632]
threshs = [0, 3, 10, 20]

eff_files = [ROOT.TFile(name) for name in eff_files]
rate_files = [ROOT.TFile(name) for name in rate_files]

outdir = 'plots5'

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

#exit()
#cumulative rate histograms are written without errors, so rebuild them as poisson errors
#each event is filled with the same weight w, so w = error^2/content in the (non-cumulative) eta rate histogram
def add_rate_errors(rate_file, hist):
    if any(hist.GetBinError(i) > 0 for i in range(1, hist.GetNbinsX()+1)):
        return
    eta_hist = rate_file.Get('tk_1st_rateeta_0')
    weight = sum(eta_hist.GetBinError(i)**2 for i in range(1, eta_hist.GetNbinsX()+1)) / eta_hist.Integral()
    for i in range(1, hist.GetNbinsX()+1):
        hist.SetBinError(i, (hist.GetBinContent(i)*weight)**0.5)

#now do rates vs pt for each region
rate_regions = ['Barrel', 'Overlap', 'Endcap', '']
c.SetLogy()
for region in rate_regions:

    regionname = region.lower() if region else 'inclusive'
    stack = ROOT.THStack(f'stack_{regionname}', f'{region} rates' if region else 'Rates')

    '''
    kmtf_rate = rate_files[0].Get(f'kmtf_prompt_rate{region}')
    kmtf_rate.SetLineColor(ROOT.TColor.GetColorTransparent(632, 1))
    kmtf_rate.SetTitle('KMTF_prompt')
    stack.Add(kmtf_rate)
    '''

    for (rate_file, color, label) in zip(rate_files, colors, labels):
        tps_rate = rate_file.Get(f'tk_1st_rate{region}')
        add_rate_errors(rate_file, tps_rate)
        tps_rate.SetLineColor(ROOT.TColor.GetColorTransparent(color, 1))
        tps_rate.SetTitle('TPS ' + label)
        tps_rate.SetLineWidth(5)
        stack.Add(tps_rate)

    stack.Draw('nostack hist')
    stack.Draw('nostack E1 same')
    stack.GetXaxis().SetTitle('p_{T} (GeV)')
    stack.GetYaxis().SetTitle('Rate (kHz)')
    stack.GetXaxis().SetRangeUser(0, 50)
    #stack is drawn twice (lines + errorbars), so build legend by hand to avoid duplicate entries
    legend = ROOT.TLegend(0.55, 0.7, 0.85, 0.85)
    for hist in stack.GetHists():
        legend.AddEntry(hist, hist.GetTitle(), 'l')
    legend.Draw()
    c.SaveAs(f'rates_{regionname}_50.png')
    stack.GetXaxis().SetRangeUser(0, 20)
    c.SaveAs(f'rates_{regionname}_20.png')


#now do rates vs eta at each pt threshold
rate_eta_threshs = [0, 3, 5, 10, 15, 20, 30]
os.mkdir('rates_eta')
os.chdir('rates_eta')
c.SetLogy(0)

for thresh in rate_eta_threshs:

    stack = ROOT.THStack(f'stack_eta{thresh}', f'Rate vs #eta (p_{{T}} > {thresh} GeV)')
    if thresh == 0:
        stack.SetTitle('Total rate vs #eta')

    for (rate_file, color, label) in zip(rate_files, colors, labels):
        tps_rate = rate_file.Get(f'tk_1st_rateeta_{thresh}')
        tps_rate.SetLineColor(ROOT.TColor.GetColorTransparent(color, 1))
        tps_rate.SetTitle('TPS ' + label)
        tps_rate.SetLineWidth(5)
        stack.Add(tps_rate)

    stack.Draw('nostack hist')
    stack.GetXaxis().SetTitle('#eta')
    stack.GetYaxis().SetTitle('Rate (kHz)')
    stack.SetMinimum(0)
    stack.SetMaximum(1.5*stack.GetMaximum('nostack'))
    stack.Draw('nostack E1 same')
    #stack is drawn twice (lines + errorbars), so build legend by hand to avoid duplicate entries
    legend = ROOT.TLegend(0.55, 0.7, 0.85, 0.85)
    for hist in stack.GetHists():
        legend.AddEntry(hist, hist.GetTitle(), 'l')
    legend.Draw()
    c.SaveAs(f'{thresh}.png')

os.chdir('..')
