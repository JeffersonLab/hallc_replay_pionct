

void hdc_dist(int rnum, int nevent = -1)
{

	gStyle->SetOptStat(0);
	gStyle->SetHistLineWidth(3);
 	gStyle->SetPadLeftMargin(0.15);
	gStyle->SetTitleOffset(1.9, "Y");
       	TString fname_cal = Form("../../../../ROOTfiles/hms_coin_replay_production_%d_%d.root", rnum, nevent);

 // TString fname_cal = Form("ROOTfiles/coin_replay_production_%d_%d.root", rnum, nevent);

  TFile* inf_cal = new TFile(fname_cal.Data(), "READ");
  if (!inf_cal || inf_cal->IsZombie()) {
    std::cout << "Cannot open " << fname_cal << std::endl;
    return;
  }
  TTree* T= (TTree*)inf_cal->Get("T");
  if (!T) {
    std::cout << "No tree 'T' in " << fname_cal << std::endl;
    return;
  }

  TString hdc_plane_dist = "H.dc.1u1.dist"; 
  TH1F* hcal = new TH1F("hcal", "" , 500, -0.1, 0.6);
  T->Project(hcal->GetName(), hdc_plane_dist.Data(), ""); 
  hcal->SetDirectory(gROOT); 
  inf_cal->Close(); 

   TString fname_uncal = Form("../../../../ROOTfiles/hms_coin_replay_production_all_%d_%d_uncal.root", rnum, nevent);
 
    //TString fname_uncal = Form("../../../../ROOTfiles/coin_replay_production_%d_%d.root", rnum, nevent);
    //TString fname_uncal = Form("hms_%d.root", rnum);
    TFile* inf_uncal = new TFile(fname_uncal.Data(), "READ");
  if (!inf_uncal || inf_uncal->IsZombie()) {
    std::cout << "Cannot open " << fname_uncal << std::endl;
    return;
  }
  TTree* T_uncal = (TTree*)inf_uncal->Get("T");
  if (!T_uncal) {
    std::cout << "No tree 'T' in " << fname_uncal << std::endl;
    return;
  }

  TString hdc_plane_dist_uncal = "H.dc.1u1.dist"; 
  TH1F* h_uncal = new TH1F("h_uncal", "" , 500, -0.1, 0.6);
  T_uncal->Project(h_uncal->GetName(), hdc_plane_dist_uncal.Data(), "");
  h_uncal->SetDirectory(gROOT);
inf_uncal->Close();

hcal->GetXaxis()->SetTitle("Drift Distance (cm)");
hcal->GetYaxis()->SetTitle("Counts"); 

 TCanvas* c1 = new TCanvas("c", "c", 800, 600);
 hcal->SetLineColor(kBlue); 
 h_uncal->SetLineColor(kRed);
 hcal->Draw("hist"); 
 h_uncal->Draw("hist same"); 
   auto legend = new TLegend(0.1,0.7,0.48,0.9);
 legend->SetTextSize(0.04);
   legend->AddEntry(hcal, "Calibrated");
 legend->AddEntry(h_uncal, "Uncalibrated");
legend->Draw();  
c1->cd();
 TLatex *title = new TLatex();
title->SetNDC();                // Use normalized coordinates (0 to 1)
title->SetTextAlign(22);        // Center horizontally and vertically
title->SetTextSize(0.04);       // Set text size before drawing
title->DrawLatex(0.5, 0.96, "HMS Drift Distance: Plane 1u1");

}
