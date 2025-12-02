import uproot
import matplotlib.pyplot as plt
import awkward as ak
import numpy as np
import mplhep
import re
from collections import Counter
import pandas as pd
import os

#filenames = ["output_ctau-1-mA-2p00-mpi-10.root"]
#filenames = ["output_ctau-10-mA-2p00-mpi-10.root"]
#filenames = ["output_ctau-100-mA-2p00-mpi-10.root"]
filenames = ["output_ctau-1-mA-2p00-mpi-10.root", "output_ctau-10-mA-2p00-mpi-10.root", "output_ctau-100-mA-2p00-mpi-10.root"]
#filenames = ["output_test.root"]

def deltaR(eta1, phi1, eta2, phi2):
    dphi = (phi1 - phi2 + np.pi) % (2 * np.pi) - np.pi
    deta = eta1 - eta2
    return np.sqrt(deta*deta + dphi*dphi)

def inc(ctau, counters):
    if ctau == '1':   counters[0][0] += 1
    elif ctau == '10': counters[1][0] += 1
    elif ctau == '100': counters[2][0] += 1

def save_plots_from_lists(selected_gen_pt, selected_Pat_pt, selected_pt_NoVtx, selected_pt_Vtx,
                        subleading_gen_pt, subleading_Pat_pt, subleading_NoVtx_pt, subleading_Vtx_pt, selected_gen_phi,
                        selected_Pat_phi, selected_phi_NoVtx, selected_phi_Vtx, selected_gen_lxy, selected_Pat_lxy,
                        selected_NoVtx_lxy, selected_Vtx_lxy, selected_trigger_lxy_Gen, selected_trigger_lxy_Pat,
                        selected_trigger_lxy_NoVtx, selected_trigger_lxy_Vtx,
                        selected_trigger_SingleMu_lxy_Pat, selected_trigger_SingleMu_lxy_NoVtx, selected_trigger_SingleMu_lxy_Vtx,
                        outdir="plots", ctau=None, mA=None, mpi=None):
    os.makedirs(outdir, exist_ok=True)
    print('Plotting in directory: ', outdir)

    ctau_str = str(ctau) if ctau is not None else "unknown"
    mA_str   = str(mA)   if mA   is not None else "?"
    mpi_str  = str(mpi)  if mpi  is not None else "?"

    info_text = f"$m_A$ = {mA_str} GeV\n$m_{{\\pi}}$ = {mpi_str} GeV\n$c\\tau$ = {ctau_str} mm\npt threshold = 3 GeV"

    selected_gen_pt = np.asarray(selected_gen_pt)
    selected_Pat_pt = np.asarray(selected_Pat_pt)
    selected_pt_NoVtx = np.asarray(selected_pt_NoVtx)
    selected_pt_Vtx = np.asarray(selected_pt_Vtx)

    ################################
    ####### pt distributions #######
    ################################

    pt_bins = np.arange(0, 61, 1)
    plt.figure(figsize=(8,6))
    plt.hist(selected_gen_pt, bins=pt_bins, histtype='step', label="GEN pT (≥2 muons)")
    plt.hist(selected_Pat_pt, bins=pt_bins, histtype='step', label="PAT Muon pT")
    plt.hist(selected_pt_NoVtx, bins=pt_bins, histtype='step', label="SCT Muon pT NoVtx")
    plt.hist(selected_pt_Vtx, bins=pt_bins, histtype='step', label="SCT Muon pT Vtx")
    plt.xlabel("Muon pT [GeV]")
    plt.ylabel("Entries")
    plt.legend()
    plt.text(0.75, 0.5, info_text, transform=plt.gca().transAxes,
             fontsize=10, va='center', bbox=dict(boxstyle="round", fc="white", alpha=0.7))
    plt.savefig(os.path.join(outdir, f"pt_hist_ctau_{ctau_str}.png"))
    plt.close()

    ################################
    ######### pt triggers ##########
    ################################

    subleading_gen_pt = np.asarray(subleading_gen_pt)
    subleading_Pat_pt = np.asarray(subleading_Pat_pt)
    subleading_NoVtx_pt = np.asarray(subleading_NoVtx_pt)
    subleading_Vtx_pt = np.asarray(subleading_Vtx_pt)

    pt_trigger_bins = np.arange(0, 26, 1)
    plt.figure(figsize=(8,6))
    plt.hist(subleading_gen_pt, bins=pt_trigger_bins, histtype='step', label="GEN pT (≥2 muons)")
    plt.hist(subleading_Pat_pt, bins=pt_trigger_bins, histtype='step', label="PAT DoubleMu")
    plt.hist(subleading_NoVtx_pt, bins=pt_trigger_bins, histtype='step', label="SCT NoVtx DoubleMu")
    plt.hist(subleading_Vtx_pt, bins=pt_trigger_bins, histtype='step', label="SCT Vtx DoubleMu")
    plt.xlabel("Subleading Muon pT [GeV]")
    plt.ylabel("Entries")
    plt.legend()
    plt.text(0.75, 0.4, info_text, transform=plt.gca().transAxes,
             fontsize=10, va='center', bbox=dict(boxstyle="round", fc="white", alpha=0.7))
    plt.savefig(os.path.join(outdir, f"pt_hist_triggers_ctau_{ctau_str}.png"))
    plt.close()

    ################################
    ####### pt efficiencies ########
    ################################

    gen_pt_counts, _  = np.histogram(selected_gen_pt, bins=pt_bins)
    pat_pt_counts, _  = np.histogram(selected_Pat_pt, bins=pt_bins)
    sct_pt_counts_NoVtx, _  = np.histogram(selected_pt_NoVtx, bins=pt_bins)
    sct_pt_counts_Vtx, _  = np.histogram(selected_pt_Vtx, bins=pt_bins)

    eff_pt_pat = np.divide(pat_pt_counts, gen_pt_counts, out=np.zeros_like(pat_pt_counts, dtype=float), where=gen_pt_counts!=0)
    eff_pt_sct_NoVtx = np.divide(sct_pt_counts_NoVtx, gen_pt_counts, out=np.zeros_like(sct_pt_counts_NoVtx, dtype=float), where=gen_pt_counts!=0)
    eff_pt_sct_Vtx = np.divide(sct_pt_counts_Vtx, gen_pt_counts, out=np.zeros_like(sct_pt_counts_Vtx, dtype=float), where=gen_pt_counts!=0)

    bin_centers = 0.5 * (pt_bins[1:] + pt_bins[:-1])
    plt.figure()
    plt.plot(bin_centers, eff_pt_pat, drawstyle='steps-mid', label='PAT Efficiency')
    plt.plot(bin_centers, eff_pt_sct_NoVtx, drawstyle='steps-mid', label='SCT NoVtx Efficiency')
    plt.plot(bin_centers, eff_pt_sct_Vtx, drawstyle='steps-mid', label='SCT Vtx Efficiency')
    plt.xlabel("Muon $p_T$ [GeV]")
    plt.ylabel("Efficiency")
    plt.ylim(0, 1.1)
    plt.grid(True)
    plt.legend()
    plt.text(0.75, 0.4, info_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='center', bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.savefig(f"plots/pt_efficiency_ctau_{ctau}.png")
    plt.clf()
    
    ################################
    ### pt trigger efficiencies ####
    ################################

    gen_subleading_pt_counts, _ = np.histogram(subleading_gen_pt, bins=pt_trigger_bins)
    pat_event_RECO_pt_counts, _  = np.histogram(subleading_Pat_pt, bins=pt_trigger_bins)
    sct_event_RECO_pt_counts_NoVtx, _  = np.histogram(subleading_NoVtx_pt, bins=pt_trigger_bins)
    sct_event_RECO_pt_counts_Vtx, _  = np.histogram(subleading_Vtx_pt, bins=pt_trigger_bins)

    pat_trigger_pt_counts, _  = np.histogram(subleading_Pat_pt, bins=pt_trigger_bins)
    sct_trigger_pt_counts_NoVtx, _  = np.histogram(subleading_NoVtx_pt, bins=pt_trigger_bins)
    sct_trigger_pt_counts_Vtx, _  = np.histogram(subleading_Vtx_pt, bins=pt_trigger_bins)

    eff_event_RECO_pt_pat = np.divide(pat_event_RECO_pt_counts, gen_subleading_pt_counts, out=np.zeros_like(pat_event_RECO_pt_counts, dtype=float), where=gen_subleading_pt_counts!=0)
    eff_event_RECO_pt_sct_NoVtx = np.divide(sct_event_RECO_pt_counts_NoVtx, gen_subleading_pt_counts, out=np.zeros_like(sct_event_RECO_pt_counts_NoVtx, dtype=float), where=gen_subleading_pt_counts!=0)
    eff_event_RECO_pt_sct_Vtx = np.divide(sct_event_RECO_pt_counts_Vtx, gen_subleading_pt_counts, out=np.zeros_like(sct_event_RECO_pt_counts_Vtx, dtype=float), where=gen_subleading_pt_counts!=0)

    eff_trigger_pt_pat = np.divide(pat_trigger_pt_counts, gen_subleading_pt_counts, out=np.zeros_like(pat_trigger_pt_counts, dtype=float), where=gen_subleading_pt_counts!=0)
    eff_trigger_pt_sct_NoVtx = np.divide(sct_trigger_pt_counts_NoVtx, gen_subleading_pt_counts, out=np.zeros_like(sct_trigger_pt_counts_NoVtx, dtype=float), where=gen_subleading_pt_counts!=0)
    eff_trigger_pt_sct_Vtx = np.divide(sct_trigger_pt_counts_Vtx, gen_subleading_pt_counts, out=np.zeros_like(sct_trigger_pt_counts_Vtx, dtype=float), where=gen_subleading_pt_counts!=0)

    bin_centers = 0.5 * (pt_trigger_bins[1:] + pt_trigger_bins[:-1])
    plt.figure()
    plt.plot(bin_centers, eff_event_RECO_pt_pat, drawstyle='steps-mid', label='PAT Event RECO')
    plt.plot(bin_centers, eff_event_RECO_pt_sct_NoVtx, drawstyle='steps-mid', label='SCT NoVtx Event RECO')
    plt.plot(bin_centers, eff_event_RECO_pt_sct_Vtx, drawstyle='steps-mid', label='SCT Vtx Event RECO')

    plt.plot(bin_centers, eff_trigger_pt_pat, drawstyle='steps-mid', label='Trigger PAT')
    plt.plot(bin_centers, eff_trigger_pt_sct_NoVtx, drawstyle='steps-mid', label='Trigger SCT NoVtx')
    plt.plot(bin_centers, eff_trigger_pt_sct_Vtx, drawstyle='steps-mid', label='Trigger SCT Vtx')

    plt.xlabel("Subleading Muon $p_T$ [GeV]")
    plt.ylabel("Efficiency")
    plt.ylim(0, 1.1)
    plt.grid(True)
    plt.legend()
    plt.text(0.75, 0.4, info_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='center', bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.savefig(f"plots/pt_trigger_efficiency_ctau_{ctau}.png")
    plt.clf()
    
    ################################
    ####### eta distributions ######
    ################################

    eta_bins = np.linspace(-3, 3, 60)
    plt.hist(selected_gen_eta, bins=eta_bins, histtype='step', label="Gen η (≥2 muons)")
    plt.hist(selected_Pat_eta, bins=eta_bins, histtype='step', label="PAT Muon η")
    plt.hist(selected_eta_NoVtx, bins=eta_bins, histtype='step', label="SCT Muon η NoVtx")
    plt.hist(selected_eta_Vtx, bins=eta_bins, histtype='step', label="SCT Muon η Vtx")

    plt.xlabel("Muon η")
    plt.ylabel("Entries")
    plt.legend()
    plt.text(0.75, 0.75, info_text, transform=plt.gca().transAxes,
             fontsize=10, verticalalignment='center',
             bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.savefig(f"plots/eta_hist_ctau_{ctau}.png")
    plt.clf()


    ################################
    ####### phi distributions ######
    ################################

    phi_bins = np.linspace(-np.pi, np.pi, 64)
    plt.hist(selected_gen_phi, bins=phi_bins, histtype='step', label="Gen φ (≥2 muons)")
    plt.hist(selected_Pat_phi, bins=phi_bins, histtype='step', label="PAT Muon φ")
    plt.hist(selected_phi_NoVtx, bins=phi_bins, histtype='step', label="SCT Muon φ NoVtx")
    plt.hist(selected_phi_Vtx, bins=phi_bins, histtype='step', label="SCT Muon φ Vtx")

    plt.xlabel("Muon φ [rad]")
    plt.ylabel("Entries")
    plt.legend()
    plt.text(0.75, 0.6, info_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='center', bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.savefig(f"plots/phi_hist_ctau_{ctau}.png")
    plt.clf()

    
    ################################
    ###### lxy distributions #######
    ################################


    lxy_bins = np.linspace(0, 70, 101)
    plt.figure()
    plt.hist(selected_gen_lxy, bins=lxy_bins, histtype='step', label="Gen Lxy (≥2 muons)")
    plt.hist(selected_Pat_lxy, bins=lxy_bins, histtype='step', label="RECO PAT Lxy")
    plt.hist(selected_NoVtx_lxy, bins=lxy_bins, histtype='step', label="RECO SCT Lxy (NoVtx)")
    plt.hist(selected_Vtx_lxy, bins=lxy_bins, histtype='step', label="RECO SCT Lxy (Vtx)")
    plt.xlabel("Lxy [cm]")
    plt.ylabel("Entries")
    plt.legend()
    plt.text(0.75, 0.5, info_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='center', bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.grid(True)
    plt.savefig(f"plots/lxy_hist_ctau_{ctau}_pt_{pt_thresh}GeV.png")
    plt.clf()
    

    ################################
    ###### lxy efficiencies ########
    ################################

    gen_lxy_counts, _ = np.histogram(selected_gen_lxy, bins=lxy_bins)
    NoVtx_lxy_counts, _ = np.histogram(selected_NoVtx_lxy, bins=lxy_bins)
    Vtx_lxy_counts, _ = np.histogram(selected_Vtx_lxy, bins=lxy_bins)
    Pat_lxy_counts, _ = np.histogram(selected_Pat_lxy, bins=lxy_bins)

    eff_lxy_NoVtx = np.divide(NoVtx_lxy_counts, gen_lxy_counts,out=np.zeros_like(NoVtx_lxy_counts, dtype=float), where=gen_lxy_counts != 0)
    eff_lxy_Vtx = np.divide(Vtx_lxy_counts, gen_lxy_counts,out=np.zeros_like(Vtx_lxy_counts, dtype=float), where=gen_lxy_counts != 0)
    eff_lxy_Pat = np.divide(Pat_lxy_counts, gen_lxy_counts,out=np.zeros_like(Pat_lxy_counts, dtype=float), where=gen_lxy_counts != 0)

    bin_centers = 0.5 * (lxy_bins[:-1] + lxy_bins[1:])

    plt.figure()
    plt.plot(bin_centers, eff_lxy_Pat, drawstyle='steps-mid', label="Pat")
    plt.plot(bin_centers, eff_lxy_NoVtx, drawstyle='steps-mid', label="SCT NoVtx")
    plt.plot(bin_centers, eff_lxy_Vtx, drawstyle='steps-mid', label="SCT Vtx")
    
    plt.xlabel("Lxy [cm]")
    plt.ylabel("Efficiency")
    plt.ylim(0, 1.1)
    plt.text(0.75, 0.5, info_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='center', bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.grid(True)
    plt.legend()
    plt.savefig(f"plots/lxy_efficiency_ctau_{ctau}_pt_{pt_thresh}GeV.png")
    plt.clf()

    ################################
    ######## lxy triggers ##########
    ################################

    plt.figure()
    plt.hist(selected_trigger_lxy_Gen, bins=lxy_bins, histtype='step', label="Gen Lxy (≥2 muons)")
    plt.hist(selected_trigger_lxy_Pat, bins=lxy_bins, histtype='step', label="PAT DoubleMu")
    plt.hist(selected_trigger_lxy_NoVtx, bins=lxy_bins, histtype='step', label="SCT DoubleMu (NoVtx)")
    plt.hist(selected_trigger_lxy_Vtx, bins=lxy_bins, histtype='step', label="SCT DubleMu (Vtx)")
    plt.hist(selected_trigger_SingleMu_lxy_Pat, bins=lxy_bins, histtype='step', label="Pat SingleMu")
    plt.hist(selected_trigger_SingleMu_lxy_Vtx, bins=lxy_bins, histtype='step', label="SCT SingleMu (Vtx)")
    plt.hist(selected_trigger_SingleMu_lxy_NoVtx, bins=lxy_bins, histtype='step', label="SCT SingleMu (NoVtx)")
    plt.xlabel("Lxy [cm]")
    plt.ylabel("Entries")
    plt.legend()
    plt.text(0.75, 0.4, info_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='center', bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.grid(True)
    plt.savefig(f"plots/lxy_trigger_hist_ctau_{ctau}_pt_{pt_thresh}GeV.png")
    plt.clf()
    

    #################################
    #### lxy trigger efficiencies ###
    #################################

    gen_trigger_lxy_counts, _ = np.histogram(selected_trigger_lxy_Gen, bins=lxy_bins)
    NoVtx_trigger_lxy_counts, _ = np.histogram(selected_trigger_lxy_NoVtx, bins=lxy_bins)
    Vtx_trigger_lxy_counts, _ = np.histogram(selected_trigger_lxy_Vtx, bins=lxy_bins)
    Pat_trigger_lxy_counts, _ = np.histogram(selected_trigger_lxy_Pat, bins=lxy_bins)

    NoVtx_trigger_SingleMu_lxy_counts, _ = np.histogram(selected_trigger_SingleMu_lxy_NoVtx, bins=lxy_bins)
    Vtx_trigger_SingleMu_lxy_counts, _ = np.histogram(selected_trigger_SingleMu_lxy_Vtx, bins=lxy_bins)
    Pat_trigger_SingleMu_lxy_counts, _ = np.histogram(selected_trigger_SingleMu_lxy_Pat, bins=lxy_bins)

    eff_trigger_lxy_NoVtx = np.divide(NoVtx_trigger_lxy_counts, gen_trigger_lxy_counts,out=np.zeros_like(NoVtx_trigger_lxy_counts, dtype=float), where=gen_trigger_lxy_counts != 0)
    eff_trigger_lxy_Vtx = np.divide(Vtx_trigger_lxy_counts, gen_trigger_lxy_counts,out=np.zeros_like(Vtx_trigger_lxy_counts, dtype=float), where=gen_trigger_lxy_counts != 0)
    eff_trigger_lxy_Pat = np.divide(Pat_trigger_lxy_counts, gen_trigger_lxy_counts,out=np.zeros_like(Pat_trigger_lxy_counts, dtype=float), where=gen_trigger_lxy_counts != 0)

    eff_trigger_SingleMu_lxy_NoVtx = np.divide(NoVtx_trigger_SingleMu_lxy_counts, gen_trigger_lxy_counts,out=np.zeros_like(NoVtx_trigger_SingleMu_lxy_counts, dtype=float), where=gen_trigger_lxy_counts != 0)
    eff_trigger_SingleMu_lxy_Vtx = np.divide(Vtx_trigger_SingleMu_lxy_counts, gen_trigger_lxy_counts,out=np.zeros_like(Vtx_trigger_SingleMu_lxy_counts, dtype=float), where=gen_trigger_lxy_counts != 0)
    eff_trigger_SingleMu_lxy_Pat = np.divide(Pat_trigger_SingleMu_lxy_counts, gen_trigger_lxy_counts,out=np.zeros_like(Pat_trigger_SingleMu_lxy_counts, dtype=float), where=gen_trigger_lxy_counts != 0)


    plt.figure()
    plt.plot(bin_centers, eff_trigger_lxy_Pat, drawstyle='steps-mid', label="Pat")
    plt.plot(bin_centers, eff_trigger_lxy_NoVtx, drawstyle='steps-mid', label="SCT NoVtx")
    plt.plot(bin_centers, eff_trigger_lxy_Vtx, drawstyle='steps-mid', label="SCT Vtx")

    plt.plot(bin_centers, eff_trigger_SingleMu_lxy_Pat, drawstyle='steps-mid', label="Pat SingleMu")
    plt.plot(bin_centers, eff_trigger_SingleMu_lxy_NoVtx, drawstyle='steps-mid', label="SCT NoVtx SingleMu")
    plt.plot(bin_centers, eff_trigger_SingleMu_lxy_Vtx, drawstyle='steps-mid', label="SCT Vtx SingleMu")
    
    plt.xlabel("Lxy [cm]")
    plt.ylabel("Efficiency")
    plt.ylim(0, 1.1)
    plt.text(0.75, 0.5, info_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='center', bbox=dict(boxstyle="round", facecolor="white", alpha=0.7))
    plt.grid(True)
    plt.legend()
    plt.savefig(f"plots/lxy_trigger_efficiency_ctau_{ctau}_pt_{pt_thresh}GeV.png")
    plt.clf()

for filename in filenames:
  file = uproot.open(filename)
  tree = file["tout"]
  
  match = re.search(r"ctau-(\d+)-mA-(\d+p\d+)-mpi-(\d+)", filename)
  if match:
      ctau = match.group(1)
      mA = match.group(2).replace("p", ".")
      mpi = match.group(3)
      title = f"ctau = {ctau} mm, mA = {mA} GeV, mpi = {mpi} GeV"
  else:
      title = "Unknown Model Parameters"
      ctau = 'test'
      mA = 'test'
      mpi = 'test'
  
  print(title)

  
  print('Reading the tree...')
  
  ###L1 seeds
  #Single Muon
  L1_SingleMu11_SQ14_BMTF = tree["L1_SingleMu11_SQ14_BMTF"].array()
  L1_SingleMu10_SQ14_BMTF = tree["L1_SingleMu10_SQ14_BMTF"].array()
  
  combined_L1_singleMu = [
    L1_SingleMu11_SQ14_BMTF,
    L1_SingleMu10_SQ14_BMTF
  ]
  
  pass_L1_singleMu = [int(any(bits)) for bits in zip(*combined_L1_singleMu)]
  
  #Double muon
  L1_DoubleMu0_Upt8_SQ_er2p0 = tree["L1_DoubleMu0_Upt8_SQ_er2p0"].array()
  L1_DoubleMu0_Upt7_SQ_er2p0 = tree["L1_DoubleMu0_Upt7_SQ_er2p0"].array()
  L1_DoubleMu_15_7 = tree["L1_DoubleMu_15_7"].array()
  L1_DoubleMu4p5er2p0_SQ_OS_Mass_Min7 = tree["L1_DoubleMu4p5er2p0_SQ_OS_Mass_Min7"].array()
  L1_DoubleMu4p5er2p0_SQ_OS_Mass_7to18 = tree["L1_DoubleMu4p5er2p0_SQ_OS_Mass_7to18"].array()
  L1_DoubleMu8_SQ = tree["L1_DoubleMu8_SQ"].array()
  L1_DoubleMu4er2p0_SQ_OS_dR_Max1p6 = tree["L1_DoubleMu4er2p0_SQ_OS_dR_Max1p6"].array()
  L1_DoubleMu0er1p4_SQ_OS_dR_Max1p4 = tree["L1_DoubleMu0er1p4_SQ_OS_dR_Max1p4"].array()
  L1_DoubleMu4p5_SQ_OS_dR_Max1p2 = tree["L1_DoubleMu4p5_SQ_OS_dR_Max1p2"].array()
  L1_DoubleMu0_Upt15_Upt7 = tree["L1_DoubleMu0_Upt15_Upt7"].array()
  L1_DoubleMu0_Upt6_IP_Min1_Upt4 = tree["L1_DoubleMu0_Upt6_IP_Min1_Upt4"].array()
  L1_DoubleMu0_Upt6_SQ_er2p0 = tree["L1_DoubleMu0_Upt6_SQ_er2p0"].array()
  
  combined_L1_doubleMu = [
      L1_DoubleMu0_Upt8_SQ_er2p0,
      L1_DoubleMu0_Upt7_SQ_er2p0,
      L1_DoubleMu_15_7,
      L1_DoubleMu4p5er2p0_SQ_OS_Mass_Min7,
      L1_DoubleMu4p5er2p0_SQ_OS_Mass_7to18,
      L1_DoubleMu8_SQ,
      L1_DoubleMu4er2p0_SQ_OS_dR_Max1p6,
      L1_DoubleMu0er1p4_SQ_OS_dR_Max1p4,
      L1_DoubleMu4p5_SQ_OS_dR_Max1p2,
      L1_DoubleMu0_Upt15_Upt7,
      L1_DoubleMu0_Upt6_IP_Min1_Upt4,
      L1_DoubleMu0_Upt6_SQ_er2p0
  ]
  pass_L1_doubleMu = [int(any(bits)) for bits in zip(*combined_L1_doubleMu)]
  
  combined_L1_all = [pass_L1_doubleMu, pass_L1_singleMu]
  
  
  ### HLT Scouting
  #Single Muon
  Scouting_SingleMu = tree["DST_PFScouting_SingleMuon_v*"].array()
  
  combined_SingleMu_Scouting = [pass_L1_singleMu, Scouting_SingleMu]
  pass_SingleMu_Scouting = [int(all(bits)) for bits in zip(*combined_SingleMu_Scouting)]
  
  #Double Muon
  Scouting_DoubleMu = tree["DST_PFScouting_DoubleMuon_v*"].array()
  
  combined_DoubleMu_Scouting = [pass_L1_doubleMu, Scouting_DoubleMu]
  pass_DoubleMu_Scouting = [int(all(bits)) for bits in zip(*combined_DoubleMu_Scouting)]
  
  
  ### HLT Parking
  #Single Muon
  HLT_Mu9 = tree["HLT_Mu9_Barrel_L1HP10_IP6_v*"].array()
  HLT_Mu10 = tree["HLT_Mu10_Barrel_L1HP11_IP6_v*"].array()
  HLT_Mu7 = tree["HLT_Mu7_Barrel_L1HP8_IP6_v*"].array()
  HLT_Mu8 = tree["HLT_Mu8_Barrel_L1HP9_IP6_v*"].array()
  HLT_Mu0 = tree["HLT_Mu0_Barrel_L1HP6_IP6_v*"].array()
  HLT_Mu6 = tree["HLT_Mu6_Barrel_L1HP7_IP6_v*"].array()
  
  combined_PAT_HLT_singleMu = [HLT_Mu9, HLT_Mu10, HLT_Mu7, HLT_Mu8, HLT_Mu0, HLT_Mu6]
  
  pass_PAT_HLT_singleMu = [int(any(bits)) for bits in zip(*combined_PAT_HLT_singleMu)]
  
  combined_SingleMu_Parking = [pass_L1_singleMu, pass_PAT_HLT_singleMu]
  pass_SingleMu_Parking = [int(all(bits)) for bits in zip(*combined_SingleMu_Parking)]
  
  #Double Muon
  HLT_DoubleMu4_3_LowMass_v12 = tree["HLT_DoubleMu4_3_LowMass_v*"].array()
  
  combined_DoubleMu_Parking = [pass_L1_doubleMu, HLT_DoubleMu4_3_LowMass_v12]
  pass_DoubleMu_Parking = [int(all(bits)) for bits in zip(*combined_DoubleMu_Parking)]

  
  #Scouting muon variables:
  sct_Muon_pt_NoVtx = tree["sct_Muon_pt_NoVtx"].array()
  sct_Muon_eta_NoVtx = tree["sct_Muon_eta_NoVtx"].array()
  sct_Muon_phi_NoVtx = tree["sct_Muon_phi_NoVtx"].array()
  nsct_mu_NoVtx = tree["nsct_muons_NoVtx"].array()
  sct_Muon_vtxIdx_NoVtx = tree["sct_Muon_vtxIdx_NoVtx"].array()

  sct_Muon_pt_Vtx = tree["sct_Muon_pt_Vtx"].array()
  sct_Muon_eta_Vtx = tree["sct_Muon_eta_Vtx"].array()
  sct_Muon_phi_Vtx = tree["sct_Muon_phi_Vtx"].array()
  
  ##PAT variables:
  PAT_Muon_pt = tree["PAT_Muon_pt"].array()
  PAT_Muon_eta = tree["PAT_Muon_eta"].array()
  PAT_Muon_phi = tree["PAT_Muon_phi"].array()
  PAT_Muon_isGlobal = tree["PAT_Muon_isGlobal"].array()
  PAT_Muon_isTracker = tree["PAT_Muon_isTracker"].array()
  
  ##GEN variables:
  Gen_pt = tree["Gen_pt"].array()
  Gen_eta = tree["Gen_eta"].array()
  Gen_phi = tree["Gen_phi"].array()
  #Gen_m = tree["Gen_m"].array()
  Gen_vx = tree["Gen_vx"].array()
  Gen_vy = tree["Gen_vy"].array()
  Gen_vz = tree["Gen_vz"].array()
  Gen_lxy = tree["Gen_lxy"].array()
  ngenMuons = tree["Number_GenMuons"].array()

  reco_collections = {
    "PAT": {
        "pt": PAT_Muon_pt,
        "eta": PAT_Muon_eta,
        "phi": PAT_Muon_phi,
        "valid": lambda i,k: PAT_Muon_isGlobal[i][k] or PAT_Muon_isTracker[i][k],
        "match": [],
        "dict": {}
    },
    "NoVtx": {
        "pt": sct_Muon_pt_NoVtx,
        "eta": sct_Muon_eta_NoVtx,
        "phi": sct_Muon_phi_NoVtx,
        "valid": lambda i,k: True,
        "match": [],
        "dict": {}
    },
    "Vtx": {
        "pt": sct_Muon_pt_Vtx,
        "eta": sct_Muon_eta_Vtx,
        "phi": sct_Muon_phi_Vtx,
        "valid": lambda i,k: True,
        "match": [],
        "dict": {}
    }
  }
  print('Filling histograms...')

  dr_threshold = 0.1
  pt_thresh = 3

  nevents = len(Gen_eta)

  selected_gen_pt, selected_gen_eta, selected_gen_phi, selected_gen_lxy, selected_trigger_lxy_Gen, subleading_gen_pt = [], [], [], [], [], []
  selected_Pat_pt, selected_Pat_eta, selected_Pat_phi, selected_Pat_lxy, selected_trigger_lxy_Pat, selected_trigger_SingleMu_lxy_Pat, subleading_Pat_pt = [], [], [], [], [], [], []
  selected_pt_NoVtx, selected_eta_NoVtx, selected_phi_NoVtx, selected_NoVtx_lxy, selected_trigger_lxy_NoVtx, selected_trigger_SingleMu_lxy_NoVtx, subleading_NoVtx_pt = [], [], [], [], [], [], []
  selected_pt_Vtx, selected_eta_Vtx, selected_phi_Vtx, selected_Vtx_lxy, selected_trigger_lxy_Vtx, selected_trigger_SingleMu_lxy_Vtx, subleading_Vtx_pt = [], [], [], [], [], [], []

  for i in range(nevents):
    gen_eta = np.array(Gen_eta[i])
    gen_phi = np.array(Gen_phi[i])
    gen_pt  = np.array(Gen_pt[i])
    gen_lxy = np.array(Gen_lxy[i])
    valid_mask = np.abs(gen_eta) <= 2.4
    valid_gen_pt = gen_pt[valid_mask]
    valid_gen_eta = gen_eta[valid_mask]
    valid_gen_phi = gen_phi[valid_mask]
    valid_gen_lxy = gen_lxy[valid_mask]

    selected_gen_pt.extend(valid_gen_pt)
    selected_gen_eta.extend(valid_gen_eta)
    selected_gen_phi.extend(valid_gen_phi)
    lxy_mask = valid_gen_pt > pt_thresh
    selected_gen_lxy.extend(valid_gen_lxy[lxy_mask])

    added_selected_trigger_lxy_Gen = False

    second_pt = None
    second_idx = None
    if len(valid_gen_pt) >= 2:
        second_pt = np.partition(valid_gen_pt, -2)[-2]
        second_idx = int(np.argmax(np.abs(valid_gen_pt - second_pt) < 0.01))
        subleading_gen_pt.append(second_pt)

    for name, reco in reco_collections.items():
        reco_eta = np.array(reco["eta"][i])
        reco_phi = np.array(reco["phi"][i])
        reco_pt  = np.array(reco["pt"][i])

        valid_reco_mask = np.array([bool(reco["valid"](i,k)) for k in range(len(reco_pt))], dtype=bool)

        reco_eta = reco_eta[valid_reco_mask]
        reco_phi = reco_phi[valid_reco_mask]
        reco_pt  = reco_pt[valid_reco_mask]

        if len(reco_pt)==0 or len(valid_gen_pt)==0:
            continue

        dphi = reco_phi[:,None] - valid_gen_phi[None,:]
        deta = reco_eta[:,None] - valid_gen_eta[None,:]
        dr2 = dphi**2 + deta**2

        match_matrix = dr2 < dr_threshold**2

        matched_gen = np.where(match_matrix.any(axis=0))[0]

        matched_gen_pt = valid_gen_pt[matched_gen]
        matched_gen_eta = valid_gen_eta[matched_gen]
        matched_gen_phi = valid_gen_phi[matched_gen]


        matched_gen_pt_mask = valid_gen_pt[matched_gen] > 3
        matched_gen_lxy = valid_gen_lxy[matched_gen][matched_gen_pt_mask]

        if name == "PAT":
            selected_Pat_pt.extend(matched_gen_pt)
            selected_Pat_eta.extend(matched_gen_eta)
            selected_Pat_phi.extend(matched_gen_phi)
            selected_Pat_lxy.extend(matched_gen_lxy)

        elif name == "NoVtx":
            selected_pt_NoVtx.extend(matched_gen_pt)
            selected_eta_NoVtx.extend(matched_gen_eta)
            selected_phi_NoVtx.extend(matched_gen_phi)
            selected_NoVtx_lxy.extend(matched_gen_lxy)

        else:
            selected_pt_Vtx.extend(matched_gen_pt)
            selected_eta_Vtx.extend(matched_gen_eta)
            selected_phi_Vtx.extend(matched_gen_phi)
            selected_Vtx_lxy.extend(matched_gen_lxy)

    
        if second_pt is not None:
            if second_idx in matched_gen:
                if not added_selected_trigger_lxy_Gen:
                    selected_trigger_lxy_Gen.append(valid_gen_lxy[second_idx])
                    added_selected_trigger_lxy_Gen = True
                if name == "PAT":
                    if pass_DoubleMu_Parking[i]:
                        subleading_Pat_pt.append(second_pt)
                        if second_pt > 3:
                            selected_trigger_lxy_Pat.append(valid_gen_lxy[second_idx])
                    if pass_SingleMu_Parking[i]:
                        if second_pt > 3:
                            selected_trigger_SingleMu_lxy_Pat.append(valid_gen_lxy[second_idx])
                elif name == "NoVtx":
                    if pass_DoubleMu_Scouting[i]:
                        subleading_NoVtx_pt.append(second_pt)
                        if second_pt > 3:
                            selected_trigger_lxy_NoVtx.append(valid_gen_lxy[second_idx])
                    if pass_SingleMu_Scouting[i]:
                        if second_pt > 3:
                            selected_trigger_SingleMu_lxy_NoVtx.append(valid_gen_lxy[second_idx])
                elif name == "Vtx":
                    if pass_DoubleMu_Scouting[i]:
                        subleading_Vtx_pt.append(second_pt)
                        if second_pt > 3:
                            selected_trigger_lxy_Vtx.append(valid_gen_lxy[second_idx])
                    if pass_SingleMu_Scouting[i]:
                        if second_pt > 3:
                            selected_trigger_SingleMu_lxy_Vtx.append(valid_gen_lxy[second_idx])

  save_plots_from_lists(selected_gen_pt, selected_Pat_pt, selected_pt_NoVtx, selected_pt_Vtx,
                        subleading_gen_pt, subleading_Pat_pt, subleading_NoVtx_pt, subleading_Vtx_pt, selected_gen_phi,
                        selected_Pat_phi, selected_phi_NoVtx, selected_phi_Vtx, selected_gen_lxy, selected_Pat_lxy,
                        selected_NoVtx_lxy, selected_Vtx_lxy, selected_trigger_lxy_Gen, selected_trigger_lxy_Pat,
                        selected_trigger_lxy_NoVtx, selected_trigger_lxy_Vtx,
                        selected_trigger_SingleMu_lxy_Pat, selected_trigger_SingleMu_lxy_NoVtx, selected_trigger_SingleMu_lxy_Vtx,
                        outdir="plots",
                        ctau=ctau, mA=mA, mpi=mpi)
