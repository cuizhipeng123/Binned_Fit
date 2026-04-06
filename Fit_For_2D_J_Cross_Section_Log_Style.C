#include "TString.h"
#include "TH2.h"
#include "TAxis.h"
#include "TStyle.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TMultiGraph.h"
#include "TGraphErrors.h"
#include "TMath.h"
#include "TLorentzVector.h"
#include "TVector3.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TFile.h"
#include "TROOT.h"
#include <algorithm>
#include <fstream>
#include <sstream>
#include <vector>
#include <math.h>
#include "RooGlobalFunc.h"
#include "RooRealVar.h"
#include "RooFormulaVar.h"
#include "RooDataSet.h"
#include "RooCategory.h"
#include "RooPlot.h"
#include "RooPolynomial.h"
#include "RooChebychev.h"
#include "RooGaussian.h"
#include "RooBreitWigner.h"
#include "RooVoigtian.h"
#include "RooCBShape.h"
#include "RooKeysPdf.h"
#include "RooAddPdf.h"
#include "RooAddition.h"
#include "RooProdPdf.h"
#include "RooProduct.h"
#include "RooFitResult.h"
#include "RooStepFunction.h"
#include "RooGenericPdf.h"
#include "TLatex.h"
#include "RooCrystalBall.h"
#include "RooFFTConvPdf.h"
#include "RooHist.h"

using namespace RooFit;

void Fit_For_2D_J_Cross_Section_Log_Style(){
    // Load the ROOT file and tree
    TFile* f = TFile::Open("Pt_29_30.root");
    if (!f || f->IsZombie()) {
        std::cerr << "Root File Not Finded!" << std::endl;
        return;
    }
    TTree* tree = (TTree*)f->Get("tree");
    if (!tree) {
        std::cerr << "无法获取树 tree" << std::endl;
        f->Close();
        return;
    }

    // Enable only necessary branches
    tree->SetBranchStatus("*", 0);
    tree->SetBranchStatus("Mass", 1);
    tree->SetBranchStatus("Ctau", 1);
    tree->SetBranchStatus("Pt", 1);
    tree->SetBranchStatus("Rapidity", 1);
    tree->SetBranchStatus("Phi", 1);
    tree->SetBranchStatus("Eta", 1);

    // Mass Windows
    float Mass_Low_Cut  = 2.94;
    float Mass_High_Cut = 3.26;
    // Definition of mass variable
    RooRealVar Mass("Mass", "m(J/#Psi_{1}) [GeV]", Mass_Low_Cut, Mass_High_Cut);
    // Ctau Windows
    float Ctau_Low_Cut  = -0.02;
    float Ctau_High_Cut =  0.1;
    // Definition of ctau variable 
    RooRealVar Ctau("Ctau", "c#tau^{J/#psi} [cm]", Ctau_Low_Cut, Ctau_High_Cut);

    // Define the variables
    RooRealVar Eta("Eta", "Eta", -1000000, 1000000);
    RooRealVar Phi("Phi", "Phi", -1000000, 1000000); 
    RooRealVar Rapidity("Rapidity", "Rapidity", -2.5, 2.5);
    RooRealVar Pt("Pt", "Pt", 0, 210);
    Pt.setRange(29,30);

    RooArgList list = RooArgList(Mass, Ctau, Pt, Rapidity, Phi, Eta);
    
    // Create a 2D histogram for binned fit
    int nBinsMass = 160;  // Reasonable binning: ~0.002 GeV/bin (0.32 range / 160 = 0.002)
    int nBinsCtau = 120;  // Reasonable binning: ~0.001 cm/bin (0.12 range / 120 = 0.001)
    TH2D* hist = new TH2D("hist", "hist", nBinsMass, Mass_Low_Cut, Mass_High_Cut, nBinsCtau, Ctau_Low_Cut, Ctau_High_Cut);
    tree->Draw("Ctau:Mass>>hist", "Pt >= 29 && Pt < 30 && Rapidity > -2.5 && Rapidity < 2.5", "goff");  // Apply cuts if needed
    
    RooDataHist* data = new RooDataHist("data", "data", RooArgList(Mass, Ctau), hist);

    // --- Signal: Double Crystal Ball (CB1 + CB2) parameters
    RooRealVar J_Mean("J_Mean","J/psi Mass", 3.0945, 3.09, 3.10);  // shared mean
    RooRealVar J_Sigma1("J_Sigma1","CB sigma1", 1.6425e-02, 0.01, 0.035);
    RooRealVar J_Sigma2("J_Sigma2","CB sigma2", 1.6208e-02, 0.01, 0.035);
    RooRealVar J_Alpha("J_Alpha","CB alpha",5.8742e-01);
    J_Alpha.setConstant(kTRUE);
    RooRealVar J_N("J_N","CB n", 3.5162e+00);
    J_N.setConstant(kTRUE);

    RooCBShape CB1("CB1", "Crystal Ball 1", Mass, J_Mean, J_Sigma1, J_Alpha, J_N);
    RooCBShape CB2("CB2", "Crystal Ball 2", Mass, J_Mean, J_Sigma2, J_Alpha, J_N);
   
    RooRealVar J_Mass_Frac("J_Mass_Frac","CB fraction",5.0512e-01);
    J_Mass_Frac.setConstant(kTRUE);

    RooAddPdf SignalCB("SignalCB", "Double CB signal (CB1+CB2)", RooArgList(CB1, CB2), J_Mass_Frac);

    // --- Double Gaussian
    RooRealVar G1_Sigma("G1_Sigma", "Gaussian 1 sigma",2.3792e-02,0.01, 0.04);
    RooGaussian Gauss1("Gauss1", "Gaussian 1", Mass, J_Mean, G1_Sigma);

    RooRealVar G2_Sigma("G2_Sigma", "Gaussian 2 sigma",1.6694e-02,0.013, 0.05);
    RooGaussian Gauss2("Gauss2", "Gaussian 2", Mass, J_Mean, G2_Sigma);

    RooRealVar G_DoubleFrac("G_DoubleFrac","Frac of Gauss1 in DoubleGauss",6.3206e-01);
    G_DoubleFrac.setConstant(kTRUE);
    RooAddPdf DoubleGauss("DoubleGauss", "Gauss1+Gauss2", RooArgList(Gauss1, Gauss2), RooArgList(G_DoubleFrac));

    // --- Combine: Signal = DoubleGauss + DoubleCB
    RooRealVar G_Frac("G_Frac", "Frac of DoubleGauss in Signal", 8.4146e-01);
    G_Frac.setConstant(kTRUE);

    RooAddPdf CB_J_mass("Signal", "Signal = DoubleGauss + DoubleCB", RooArgList(DoubleGauss, SignalCB), RooArgList(G_Frac)); 

    // --- Background: 2nd-order Chebychev
    RooRealVar J_Cheb_P1("J_Cheb_P1", "cheby p1", -2.9984e-01,  -1.0, 1.0);
    RooRealVar J_Cheb_P2("J_Cheb_P2", "cheby p2", -3.0412e-02,  -0.1, 0.1);
    RooChebychev J_Cheb_pdf("BG", "Background Chebychev2", Mass, RooArgList(J_Cheb_P1, J_Cheb_P2));

    // Prompt Jpsi -- Ctau
    //RooRealVar ctau_JJ_Gaus_Mean("ctau_JJ_Gaus_Mean", "ctau_JJ_Gaus_Mean", -2.64242e-05, -0.001, 0.001);
    RooRealVar ctau_JJ_Gaus_Mean("ctau_JJ_Gaus_Mean", "ctau_JJ_Gaus_Mean", 0);
    RooRealVar ctau_JJ_Gaus_Sigma1("ctau_JJ_Gaus_Sigma1", "ctau_JJ_Gaus_Sigma1", 2.20688e-03, 0.0005, 0.005);
    RooRealVar ctau_JJ_Gaus_Sigma2("ctau_JJ_Gaus_Sigma2", "ctau_JJ_Gaus_Sigma2", 1.53310e-03, 0.0005, 0.01);
    RooRealVar ctau_JJ_Gaus_Frac("ctau_JJ_Gaus_Frac", "ctau_JJ_Gaus_Frac", 8.98616e-01, 0, 1);

    RooGaussian ctau1_JJ_Gaus1("ctau1_JJ_Gaus1", "ctau1_JJ_Gaus1", Ctau, ctau_JJ_Gaus_Mean, ctau_JJ_Gaus_Sigma1);
    RooGaussian ctau1_JJ_Gaus2("ctau1_JJ_Gaus2", "ctau1_JJ_Gaus2", Ctau, ctau_JJ_Gaus_Mean, ctau_JJ_Gaus_Sigma2);

    RooAddPdf lpr_pdf("lpr_pdf", "lpr_pdf", RooArgList(ctau1_JJ_Gaus1, ctau1_JJ_Gaus2), ctau_JJ_Gaus_Frac);

    // Non-prompt 
    RooRealVar tau_Decay("tau_Decay", "tau_Decay", 3.53161e-02, 0.005,0.08);
    RooGaussModel gm1_7("gm1_7", "gauss model 1_7", Ctau, ctau_JJ_Gaus_Mean, ctau_JJ_Gaus_Sigma1);
    RooGaussModel gm2_7("gm2_7", "gauss model 2_7", Ctau, ctau_JJ_Gaus_Mean, ctau_JJ_Gaus_Sigma2);

    RooAddModel gmsum_7("gmsum_7", "sum of gm1 gm2, gm3_7", RooArgList(gm1_7, gm2_7), RooArgList(ctau_JJ_Gaus_Frac));
    RooDecay lnp_pdf("lnp_pdf", "lnp_pdf", Ctau, tau_Decay, gmsum_7, RooDecay::SingleSided);
   
    // Background
    RooRealVar ctau_Mumu_Gaus_Mean("ctau_Mumu_Gaus_Mean", "ctau_Mumu_Gaus_Mean", 0.00000,-0.001, 0.001);
    RooRealVar ctau_Mumu_Gaus_Sigma1("ctau_Mumu_Gaus_Sigma1", "ctau_Mumu_Gaus_Sigma1", 1.26525e-03, 0.0, 0.01);
    RooRealVar ctau_Mumu_Gaus_Sigma2("ctau_Mumu_Gaus_Sigma2", "ctau_Mumu_Gaus_Sigma2", 4.49349e-03, 0.0, 0.1);
    RooRealVar ctau_Mumu_Gaus_Frac("ctau_Mumu_Gaus_Frac", "ctau_Mumu_Gaus_Frac", 8.00939e-01, 0, 1);

    RooGaussian ctau1_Mumu_Gaus1("ctau1_Mumu_Gaus1", "ctau1_Mumu_Gaus1", Ctau, ctau_Mumu_Gaus_Mean, ctau_Mumu_Gaus_Sigma1);
    RooGaussian ctau1_Mumu_Gaus2("ctau1_Mumu_Gaus2", "ctau1_Mumu_Gaus2", Ctau, ctau_Mumu_Gaus_Mean, ctau_Mumu_Gaus_Sigma2);

    RooAddPdf Mumu_pr_pdf("Mumu_pr_pdf", "Mumu_pr_pdf", RooArgList(ctau1_Mumu_Gaus1, ctau1_Mumu_Gaus2), ctau_Mumu_Gaus_Frac);

    RooRealVar Mumu_tau_Decay("Mumu_tau_Decay", "Mumu_tau_Decay", 0, 0.0, 1);
    RooGaussModel Mumu_gm1_7("Mumu_gm1_7", "Mumu_gauss model 1_7", Ctau, ctau_Mumu_Gaus_Mean, ctau_Mumu_Gaus_Sigma1);
    RooGaussModel Mumu_gm2_7("Mumu_gm2_7", "Mumu_gauss model 2_7", Ctau, ctau_Mumu_Gaus_Mean, ctau_Mumu_Gaus_Sigma2);

    RooAddModel Mumu_gmsum_7("Mumu_gmsum_7", "Mumu_sum of gm1 gm2, gm3_7", RooArgList(Mumu_gm1_7, Mumu_gm2_7), RooArgList(ctau_Mumu_Gaus_Frac));
    RooDecay MumuDecay_pdf("MumuDecay_pdf", "MumuDecay_pdf", Ctau, Mumu_tau_Decay, Mumu_gmsum_7, RooDecay::SingleSided);
    RooRealVar ctau_Mumu_Gaus_Frac2("ctau_Mumu_Gaus_Frac2", "ctau_Mumu_Gaus_Frac2", 1.76983e-02, 0, 1);

    RooAddPdf lbkg_pdf("lbkg_pdf", "lbkg_pdf", RooArgList(Mumu_pr_pdf, MumuDecay_pdf), ctau_Mumu_Gaus_Frac2);

    // 2D total PDF
    RooProdPdf PDF_J_Prompt("PDF_J_Prompt", "PDF_J_Prompt", RooArgList(CB_J_mass, lpr_pdf));
    RooProdPdf PDF_J_Non_prompt("PDF_J_Non_prompt", "PDF_J_Non_prompt", RooArgList(CB_J_mass, lnp_pdf));
    RooProdPdf PDF_MuMu_Background("PDF_MuMu_Background", "PDF_MuMu_Background", RooArgList(J_Cheb_pdf, lbkg_pdf));
    
    // Yield
    RooRealVar Num_J_Prompt("Num_J_Prompt", "Num_J_Prompt", 100000, 0, 1E8);
    RooRealVar Num_J_Non_prompt("Num_J_Non_prompt", "Num_J_Non_prompt", 100000, 0, 1E8);
    RooRealVar Num_MuMu_Background("Num_MuMu_Background", "Num_MuMu_Background", 100000, 0, 1E8);
    
    // Fitting function
    RooArgList PDF_Total_List(PDF_J_Prompt, PDF_J_Non_prompt, PDF_MuMu_Background);
    RooArgList Yield_Total_List(Num_J_Prompt, Num_J_Non_prompt, Num_MuMu_Background);

    RooAddPdf Total_PDF("Total_PDF", "Total_PDF", PDF_Total_List, Yield_Total_List);
    
    // Fit to
    //RooFitResult* fitResult = Total_PDF.fitTo(*data, RooFit::Extended(true), RooFit::Hesse(true), RooFit::Strategy(1), RooFit::NumCPU(4), RooFit::Save(true), RooFit::Minos(false));
    RooFitResult* fitResult = Total_PDF.fitTo(*data,
                                      Extended(kTRUE),
                                      Minos(kFALSE),
                                      Save(kTRUE),
                                      Hesse(kTRUE),
                                      RooFit::Minimizer("Minuit2","Migrad"),
                                      Strategy(1),
                                      NumCPU(4)
    );

    // Check fit quality
    double edm = fitResult->edm();
    int status = fitResult->status();
    int covQual = fitResult->covQual();
    
    std::cout << "=== 拟合质量检查 ===" << std::endl;
    std::cout << "EDM: " << edm << std::endl;
    std::cout << "Status: " << status << std::endl;
    std::cout << "Covariance Quality: " << covQual << std::endl;
    if (edm < 0.001 && status == 0 && covQual == 3) {
        std::cout << "拟合质量良好：满足 EDM < 0.001, Status = 0, CovQual = 3 的条件" << std::endl;
    } else {
        std::cout << "拟合质量未达标：" << std::endl;
        if (edm >= 0.001) std::cout << "  - EDM (" << edm << ") >= 0.001" << std::endl;
        if (status != 0) std::cout << "  - Status (" << status << ") != 0" << std::endl;
        if (covQual != 3) std::cout << "  - CovQual (" << covQual << ") != 3" << std::endl;
    }
    
    // Draw the fitting plots of Mass
    RooPlot* frame_mass = Mass.frame();
    data->plotOn(frame_mass, Name("data"));
    Total_PDF.plotOn(frame_mass, Name("all"));
    Total_PDF.plotOn(frame_mass, RooFit::Name("PDF_J_Prompt"), RooFit::Components("PDF_J_Prompt"), RooFit::LineColor(kRed));
    Total_PDF.plotOn(frame_mass, RooFit::Name("PDF_J_Non_prompt"), RooFit::Components("PDF_J_Non_prompt"), RooFit::LineColor(kBlack));
    Total_PDF.plotOn(frame_mass, RooFit::Name("PDF_MuMu_Background"), RooFit::Components("PDF_MuMu_Background"), RooFit::LineColor(kGreen));
    frame_mass->SetTitle("Fit to J/#psi mass distribution");
    
    // Create a new RooPlot for the pull distribution
    RooHist* pull = frame_mass->pullHist("data", "all");
    RooPlot* pullFrame = Mass.frame(RooFit::Range(2.94, 3.26), RooFit::Bins(256));
    pullFrame->addPlotable(pull, "p");
    pullFrame->GetXaxis()->SetTitle("m(J/#psi) [GeV]");
    pullFrame->GetXaxis()->SetTitleSize(0.15);
    pullFrame->GetXaxis()->SetLabelSize(0.12);
    pullFrame->GetYaxis()->SetTitle("Pull");
    pullFrame->GetYaxis()->SetTitleSize(0.15);
    pullFrame->GetYaxis()->SetLabelSize(0.1);
    pullFrame->GetYaxis()->SetTitleOffset(0.2);
    
    // Create a canvas and pads for the plots
    TCanvas c1("c1", "c1", 800, 600);
    c1.cd();
    TPad pad11("pad11", "pad11", 0, 0.3, 1, 1.0);
    pad11.SetTopMargin(0.08);
    pad11.SetBottomMargin(0.017);
    pad11.Draw();
    pad11.cd();
    frame_mass->Draw();
    TLegend* legend = new TLegend(0.7, 0.7, 0.9, 0.9);
    legend->SetTextSize(0.04);
    legend->AddEntry(frame_mass->findObject("data"), "Data", "l");
    legend->AddEntry(frame_mass->findObject("PDF_J_Prompt"), "PDF_J_Prompt", "l");
    legend->AddEntry(frame_mass->findObject("PDF_J_Non_prompt"), "PDF_J_Non_prompt", "l");
    legend->AddEntry(frame_mass->findObject("PDF_MuMu_Background"), "PDF_MuMu_Background", "l");
    legend->Draw();
    c1.cd();
    TPad pad12("pad12", "pad12", 0, 0.0, 1, 0.3);
    pad12.SetTopMargin(0.03);
    pad12.SetBottomMargin(0.3);
    pad12.Draw();
    pad12.cd();
    pullFrame->Draw();
    c1.SaveAs("J_Mass_29_30.png");

    // Draw the fitting plots of Ctau
    RooPlot* frame_ctau = Ctau.frame();
    frame_ctau->SetTitle("Fit to ctau distribution");
    frame_ctau->GetXaxis()->SetTitle("c#tau^{J/#Psi1} [cm]");
    frame_ctau->GetYaxis()->SetTitle("Counts");
    frame_ctau->GetYaxis()->SetTitleOffset(1.5);
    frame_ctau->GetYaxis()->SetTitleSize(0.06);
    frame_ctau->GetYaxis()->SetLabelSize(0.05);
    frame_ctau->GetXaxis()->SetTitleSize(0.06);
    frame_ctau->GetXaxis()->SetLabelSize(0.05);
    frame_ctau->SetLineColor(kBlack);
    frame_ctau->SetMarkerColor(kBlack);
    frame_ctau->SetMarkerStyle(20);
    frame_ctau->SetMarkerSize(1.2);
    frame_ctau->SetStats(0);
    frame_ctau->SetMinimum(0);
    frame_ctau->SetMaximum(1.2 * frame_ctau->GetMaximum());
    frame_ctau->SetAxisRange(Ctau_Low_Cut, Ctau_High_Cut);
    data->plotOn(frame_ctau, Name("data"));
    Total_PDF.plotOn(frame_ctau, Name("all"));
    Total_PDF.plotOn(frame_ctau, RooFit::Name("Prompt_J_PDF"), RooFit::Components("lpr_pdf"), RooFit::LineColor(kRed));
    Total_PDF.plotOn(frame_ctau, RooFit::Name("Non_prompt_J_PDF"), RooFit::Components("lnp_pdf"), RooFit::LineColor(kBlack));
    Total_PDF.plotOn(frame_ctau, RooFit::Name("Background_PDF"), RooFit::Components("lbkg_pdf"), RooFit::LineColor(kGreen));
    frame_ctau->SetTitle("Fit to J/#psi ctau distribution");

    // Create a new RooPlot for the pull distribution
    RooHist* pull2 = frame_ctau->pullHist("data", "all");
    RooPlot* pullFrame2 = Ctau.frame(RooFit::Range(Ctau_Low_Cut, Ctau_High_Cut), RooFit::Bins(96));
    pullFrame2->addPlotable(pull2, "P");

    pullFrame2->GetXaxis()->SetTitle("ctau(J/#psi) [cm]");
    pullFrame2->GetXaxis()->SetTitleSize(0.15);
    pullFrame2->GetXaxis()->SetLabelSize(0.12);
    pullFrame2->GetYaxis()->SetTitle("Pull");
    pullFrame2->GetYaxis()->SetTitleSize(0.15);
    pullFrame2->GetYaxis()->SetLabelSize(0.1);
    pullFrame2->GetYaxis()->SetTitleOffset(0.2);

    // Create a canvas and pads for the plots
    frame_ctau->SetMinimum(1e-3);
    TCanvas c2("c2", "c2", 800, 600);
    c2.cd();
    TPad pad21("pad21", "pad21", 0, 0.3, 1, 1.0);
    pad21.SetTopMargin(0.08);
    pad21.SetBottomMargin(0.017);
    pad21.SetLogy(true);
    pad21.Draw();
    pad21.cd();

    frame_ctau->Draw();
    legend->DrawClone();

    c2.cd();
    TPad pad22("pad22", "pad22", 0, 0.0, 1, 0.3);
    pad22.SetTopMargin(0.03);
    pad22.SetBottomMargin(0.3);
    pad22.Draw();
    pad22.cd();
    pullFrame2->Draw();
    c2.SaveAs("J_Ctau_29_30.png");

    // Open output file
    std::ofstream outfile("Output_29_30.txt");
    if (!outfile.is_open()) {
        std::cerr << "无法打开输出文件" << std::endl;
        f->Close();
        return;
    }

    // Output fit results to file
    outfile << "FCN=" << fitResult->minNll() << " FROM HESSE     STATUS=" << (fitResult->status() == 0 ? "OK" : "NOT OK") << std::endl;
    outfile << fitResult->numStatusHistory() << " CALLS        " << fitResult->numInvalidNLL() << " TOTAL" << std::endl;
    outfile << "EDM=" << fitResult->edm() << "      ERROR MATRIX " << (fitResult->covQual() == 3 ? "ACCURATE" : "APPROXIMATE") << std::endl; 

    // Output parameter results
    const RooArgList& floatParsFinal = fitResult->floatParsFinal();
    for (int i = 0; i < floatParsFinal.getSize(); ++i) {
        RooRealVar* var = (RooRealVar*)floatParsFinal.at(i);
        outfile << "Parameter: " << var->GetName() << std::endl;
        outfile << "Value: " << var->getVal() << std::endl;
        outfile << "Error: " << var->getError() << std::endl;
        outfile << "Error (Hi): " << var->getAsymErrorHi() << std::endl;
        outfile << "Error (Lo): " << var->getAsymErrorLo() << std::endl;
        outfile << "---------------------------------" << std::endl;
    }

    // Close file
    outfile.close();
    f->Close();
}
