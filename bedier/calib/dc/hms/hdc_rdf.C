#include <iostream> 
#include <string> 
#include <vector> 

void hdc_rdf()
{
	//        gStyle->SetOptStat(0);
        gStyle->SetHistLineWidth(1);
        gStyle->SetPadLeftMargin(0.15);
        gStyle->SetTitleOffset(1.9, "Y");
	gStyle->SetOptFit(1111);
	std::string anacuts = "H.cer.npeSum>2&&H.cal.etottracknorm>0.7&&abs(H.gtr.dp)<8.";
	
	// root file name 
	std::string fname = "../../../../ROOTfiles/hms_coin_replay_production_29011_-1.root"; 
	ROOT::EnableImplicitMT();
 	ROOT::RDataFrame data_rdf("T",fname.c_str());
	TH1F* res1 = (TH1F*)data_rdf.Filter(anacuts).Define("x1res","H.dc.residual[2]" ).Histo1D({"Calibrated", "", 600, -1, 1}, "x1res")->Clone(); 

	std::string fname_uncal = "../../../../ROOTfiles/hms_coin_replay_production_all_29011_-1_uncal.root";

	
 	ROOT::RDataFrame data_rdf_uncal("T",fname_uncal.c_str());

	TH1F* res2 = (TH1F*)data_rdf_uncal.Filter(anacuts).Define("x1res","H.dc.residual[2]" ).Histo1D({"Uncalibrated", "", 600, -1, 1}, "x1res")->Clone(); 
	
	// fit each hist to a gaussian 
	TF1* g1 = new TF1("g1", "gaus", -0.1, 0.1); 
	TF1* g2 = new TF1("g2", "gaus", -0.1, 0.1); 
		auto y_max = res1->GetMaximum(); 
	res2->SetMaximum(y_max); 

       // g1->SetLineColor(kBlue);
	g1->SetLineWidth(1); 
	g2->SetLineWidth(1); 
        //g2->SetLineColor(kRed);

	res1->Fit(g1, "R"); 
	res2->Fit(g2, "R");

	TCanvas* c = new TCanvas("c" , "c", 1200, 800);
        c->SetTitle("SHMS Drift Residual: Plane 1u1");	
	c->Divide(2,1); 

	res1->SetLineColor(kBlue); 
	res2->SetLineColor(kRed); 
	res1->GetXaxis()->SetTitle("Drift Residual (cm)");
	res1->GetYaxis()->SetTitle("Counts");
	res2->GetXaxis()->SetTitle("Drift Residual (cm)");
	res2->GetYaxis()->SetTitle("Counts");
	c->cd(1);
	res1->Draw();

	c->cd(2); 
	res2->Draw();

	c->cd();
TLatex *title = new TLatex();
title->SetNDC();                // Use normalized coordinates (0 to 1)
title->SetTextAlign(22);        // Center horizontally and vertically
title->SetTextSize(0.04);       // Set text size before drawing
title->DrawLatex(0.5, 0.96, "HMS Drift Residual: Plane 1v1");
      //    gPad->Update(); // Forces generation of the TPaveStats boxes
      // TPaveStats *st2 = (TPaveStats*)res2->FindObject("stats");
      // if (st2) {
      //  st2->SetY1NDC(0.55); // Move bottom edge down
      //  st2->SetY2NDC(0.75); // Move top edge below the first stats box
      //   }
      //gPad->Modified();
}

