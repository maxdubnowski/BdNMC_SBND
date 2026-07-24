#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>
#include <TCanvas.h>
#include <TH1F.h>
#include <TH2F.h>
#include "TEllipse.h"

// struct Data{
//   int eventNum;
//   std::string nucleon;
//   double px;
//   double py;
//   double pz;
//   double E;
//   double x;
//   double y;
//   double z;
//   double t;
//   double mass;
//   double KE; 
// };

struct Data {
  int eventNum;
  int statusCode;   // ISTHEP
  int pdgCode;      // IDHEP
  int recoilDM;
  int mother1;      // JMOHEP1
  int mother2;      // JMOHEP2
  int daughter1;    // JDAHEP1
  int daughter2;    // JDAHEP2
  double px, py, pz, E, mass;
  double x, y, z, t;
  double KE;
};


int readData(const std::string& filename, std::vector<Data>& events) {
  std::ifstream file(filename);
  if (!file.is_open()) {
    std::cerr << "Error opening file" << std::endl;
    return -1;
  }
  
  std::string line;
  while (std::getline(file, line)) {
    std::istringstream headerStream(line);
    int eventNum, numParticles;
    headerStream >> eventNum >> numParticles;
    
    //std::vector<Particle> eventParticles;
    int recoil_DM =0;
    for (int i = 0; i < numParticles; ++i) {
      Data particle;
      particle.eventNum = eventNum;
      
      // Read first line: status code, pdg code, mothers, daughters
      std::getline(file, line);
      std::istringstream line1(line);
      line1 >> particle.statusCode >> particle.pdgCode >> particle.mother1 >> particle.mother2 >> particle.daughter1 >> particle.daughter2 >> particle.px >> particle.py >> particle.pz >> particle.E >> particle.mass >> particle.x >> particle.y >> particle.z >> particle.t;
      particle.recoilDM = recoil_DM;

      if (particle.pdgCode == 18 && recoil_DM == 0){
	recoil_DM = 1;
      }
      particle.KE = particle.E - particle.mass;
      
      Data dataRow = particle;
      //std::cout << dataRow.eventNum << " " << dataRow.pdgCode << " " << dataRow.recoilDM << " " << dataRow.E << " " << dataRow.px  << " " << dataRow.py  << " " << dataRow.pz  << " " << dataRow.mass  << " " << dataRow.x  << " " << dataRow.y  << " " << dataRow.z  << " " << dataRow.t <<std::endl;

      events.push_back(particle);
    }
  }
  std::cout << "Read File" << std::endl;
  return 0;
}



void listHistogramsInFile(const std::string& filename) {
    // Open the ROOT file
    TFile* file = TFile::Open(filename.c_str(), "READ");
    if (!file || file->IsZombie()) {
        throw std::runtime_error("Failed to open ROOT file: " + filename);
    }
    
    std::cout << "Histograms in file " << filename << ":" << std::endl;
    
    TIter next(file->GetListOfKeys());
    TKey* key;
    int count = 0;
    
    while ((key = (TKey*)next())) {
        TClass* cl = gROOT->GetClass(key->GetClassName());
        if (cl->InheritsFrom("TH1")) {
            count++;
            TH1* h = (TH1*)key->ReadObj();
            std::cout << count << ". " << key->GetName() 
                     << " (Type: " << key->GetClassName() << ")"
                     << " - Title: " << h->GetTitle()
                     << " - Entries: " << h->GetEntries() << std::endl;
        }
    }
    
    if (count == 0) {
        std::cout << "No histograms found in the file." << std::endl;
    }
    
    file->Close();
    delete file;
}





TH1D* getHistogramFromFile(const std::string& filename, const std::string& histName = "") {
    // Open the ROOT file
    TFile* file = TFile::Open(filename.c_str(), "READ");
    if (!file || file->IsZombie()) {
        throw std::runtime_error("Failed to open ROOT file: " + filename);
    }
    
    TH1D* histogram = nullptr;
    
    // If a specific histogram name is provided
    if (!histName.empty()) {
        histogram = (TH1D*)file->Get(histName.c_str());
        if (!histogram) {
            file->Close();
            delete file;
            throw std::runtime_error("Histogram '" + histName + "' not found in file: " + filename);
        }
    } 
    // If no specific name is provided, get the first TH1D in the file
    else {
        TIter next(file->GetListOfKeys());
        TKey* key;
        
        while ((key = (TKey*)next())) {
            TClass* cl = gROOT->GetClass(key->GetClassName());
            if (cl->InheritsFrom("TH1D")) {
                histogram = (TH1D*)key->ReadObj();
                break;
            }
        }
        
        if (!histogram) {
            file->Close();
            delete file;
            throw std::runtime_error("No TH1D histogram found in file: " + filename);
        }
    }
    
    // Clone the histogram to make it persist after closing the file
    TH1D* histClone = (TH1D*)histogram->Clone();
    histClone->SetDirectory(0); // Detach from file
    histClone->SetLineStyle(10);
    histClone->SetLineColor(2);
    
    // Print some basic information about the retrieved histogram
    std::cout << "Retrieved histogram: " << histClone->GetName() << std::endl;
    std::cout << "Title: " << histClone->GetTitle() << std::endl;
    std::cout << "Entries: " << histClone->GetEntries() << std::endl;
    
    // Close the file
    file->Close();
    delete file;
    
    return histClone;
}







int analyzeData(const std::vector<Data>& data){

  gStyle->SetOptStat(0);
  
  TCanvas* c1 = new TCanvas("c1", "c1",800, 600 );
  TCanvas* c2 = new TCanvas("c2", "c2",800, 600 );
  TCanvas* c3 = new TCanvas("c3", "c3",800, 600 );
  TCanvas* c4 = new TCanvas("c4", "c4",800, 600 );
  TH1F *NucleonE = new TH1F("Energy Distribution of DM", "DM Energy; Total Energy [GeV]; Area Normalized entries", 100, 0.0, 7.0);
  TH2F *PositionXZ = new TH2F("PositionXZ", "XZ Position of DM; Z [m]; X [m]", 100, -100, 600, 100, -250, 250 );
  TH2F *PositionXY = new TH2F("PositionXY", "XY Position of DM; X [m]; Y [m]", 100, -300, 300, 100, -250, 250 );
  TH1F *Timing = new TH1F("Time", "Timing of DM; Time [s]; Number of entries", 100, 300, 400); 

  std::string neutrinoFile = "/nfs/disk1/users/mdubnowski/scp_GPVM/Spectra.root";
  TH1D * NeutrinoEnergy= getHistogramFromFile(neutrinoFile, "Neutrino Energy");
  TLegend* legend = new TLegend(0.7, 0.8, 0.9, 0.9);  
  for (const auto& ev : data){

    //if (ev.pdgCode != 18 && ev.pdgCode!=1) continue;
    if (ev.pdgCode != 18 || ev.recoilDM!=1) continue;
    //std::cout << "Event: " << ev.eventNum << " | PDG: "  <<ev.pdgCode << " | Recoil:  " << ev.recoilDM <<  std::endl;
    
    double p2 = ev.px * ev.px + ev.py * ev.py + ev.pz * ev.pz ;
    double p = sqrt(p2);
    double calculatedE = sqrt(p2+ ev.mass*ev.mass);
    //std::cout << "Energy = " << ev.E << " | CalculatedE = " << calculatedE << std::endl;
    NucleonE->Fill(ev.E);
    
    PositionXZ->Fill(ev.z, ev.x);
    PositionXY->Fill(ev.x, ev.y);
    Timing->Fill(ev.t);
    
  }
  
  c1->cd();
  c1->SetLogy();
  std::cout << "DM signal: " << NucleonE->Integral()<< " |  SM background: " <<NeutrinoEnergy->Integral() << std::endl;
  if (NucleonE->Integral()!=0) NucleonE->Scale(1.0 / NucleonE->Integral());
  if (NeutrinoEnergy->Integral() != 0 ) NeutrinoEnergy->Scale(1.0 / NeutrinoEnergy->Integral());
  NucleonE->Scale(53739.6);
  NeutrinoEnergy->Scale(20775330.5);

  int nbins = NucleonE->GetNbinsX(); 
  for (int i = 1; i <= nbins; ++i) {  // Bin numbering starts at 1
    double binContent = NucleonE->GetBinContent(i);
    double binError = NucleonE->GetBinError(i);
    double binLowEdge = NucleonE->GetBinLowEdge(i);
    double binWidth = NucleonE->GetBinWidth(i);
    
    std::cout << ", " <<  binError; //binContent ;// << std::endl;
  }std::cout << std::endl;

   for (int i = 1; i <= nbins; ++i) {  // Bin numbering starts at 1
    double binContent = NeutrinoEnergy->GetBinContent(i);
    double binError = NeutrinoEnergy->GetBinError(i);
    double binLowEdge = NeutrinoEnergy->GetBinLowEdge(i);
    double binWidth = NeutrinoEnergy->GetBinWidth(i);
    
    std::cout << ", " <<  binError;  // binContent ;// << std::endl;
   } std::cout << std::endl;


  legend->AddEntry(NucleonE, "DM Mass 1.92e-01 GeV ", "l");
  legend->AddEntry(NeutrinoEnergy, "Neutrino", "l");
  //NucleonE->GetYaxis()->SetRangeUser(0, 1.2*NucleonE->GetMaximum());
  NucleonE->SetMaximum(10e6);
  
  //NeutrinoEnergy->Draw("HIST");
  //NucleonE->Draw("HIST SAME");
  
  NucleonE->Draw("HIST");
  NeutrinoEnergy->Draw("HIST SAME");  
  legend->Draw();
  c1->Draw();

  c2->cd();
  PositionXZ->Draw();
  c2->Draw("colz");

  c3->cd();
  PositionXY->Draw();
  c3->Draw("colz");

  
  c4->cd();
  Timing->Draw();
  c4->Draw();
  
  return 0;
}


int energySpectra(const std::vector<Data>* allData) {

  gStyle->SetOptStat(0);
  TCanvas* c5 = new TCanvas("c5", "Secondary Energy Spectra", 800, 600);
  TH1F* NucleonE[12];
  TLegend* legend = new TLegend(0.7, 0.6, 0.9, 0.9);

  std::string legendNames[12] = {"Epsilon=1e-2 | Mass=3e-2", "Epsilon=1e-2 | Mass=3e-1", "Epsilon=1e-2 | Mass=3e-0" ,"Epsilon=1e-3 | Mass=3e-2" ,"Epsilon=1e-3 | Mass=3e-1", "Epsilon=1e-3 | Mass=3e-0" ,"Epsilon=1e-4 | Mass=3e-2", "Epsilon=1e-4 | Mass=3e-1", "Epsilon=1e-4 | Mass=3e-0","Epsilon=1e-5 | Mass=3e-2" ,"Epsilon=1e-5 | Mass=3e-1","Epsilon=1e-5 | Mass=3e-0"};
  // Some nice ROOT colors (cycle through them)
  int colors[12] = {kRed, kBlue, kGreen, kRed+1, kBlue+1, kGreen+1,
                     kRed+2, kBlue+2, kGreen+2,  kRed+3, kBlue+3, kGreen+3};

  for (int i = 0; i < 12; i++) {
    std::string histName = "NucleonE_" + std::to_string(i);
    std::string histTitle = "Energy Distribution of Nucleon " + std::to_string(i);

    NucleonE[i] = new TH1F(histName.c_str(), "Secondary Energy; Total Energy [GeV]; Number of entries", 100, 0.5, 2.5);
    NucleonE[i]->SetLineColor(colors[i]);
    NucleonE[i]->SetLineWidth(2);

    for (const auto& ev : allData[i]) {
      if (ev.pdgCode != 11 ) continue; //For Electron scattering
      //if (ev.pdgCode != 2212 || ev.pdgCode != 2112 ) continue; //For Nucleon scattering
      
      
      double p2 = ev.px * ev.px + ev.py * ev.py + ev.pz * ev.pz;
      double calculatedE = sqrt(p2 + ev.mass * ev.mass);
      NucleonE[i]->Fill(ev.E);  // or use calculatedE if preferred
    }

    if (i == 0)
      NucleonE[i]->Draw();
    else
      NucleonE[i]->Draw("SAME");

    legend->AddEntry(NucleonE[i], legendNames[i].c_str(), "l");
  }

  legend->Draw();
  c5->Update();

  return 0;
}







int Time(const std::vector<Data>* allData) {
  gStyle->SetOptStat(0);
  TCanvas* c6 = new TCanvas("c6", "Timing", 800, 600);
  TH1F* Time[12];
  TLegend* legend = new TLegend(0.7, 0.6, 0.9, 0.9);

  std::string legendNames[12] = {"Epsilon=1e-2 | Mass=3e-2", "Epsilon=1e-2 | Mass=3e-1", "Epsilon=1e-2 | Mass=3e-0" ,"Epsilon=1e-3 | Mass=3e-2" ,"Epsilon=1e-3 | Mass=3e-1", "Epsilon=1e-3 | Mass=3e-0" ,"Epsilon=1e-4 | Mass=3e-2", "Epsilon=1e-4 | Mass=3e-1", "Epsilon=1e-4 | Mass=3e-0","Epsilon=1e-5 | Mass=3e-2" ,"Epsilon=1e-5 | Mass=3e-1","Epsilon=1e-5 | Mass=3e-0"};
  // Some nice ROOT colors (cycle through them)
  int colors[12] = {kRed, kBlue, kGreen, kRed+1, kBlue+1, kGreen+1,
                     kRed+2, kBlue+2, kGreen+2,  kRed+3, kBlue+3, kGreen+3};

  for (int i = 0; i < 12; i++) {
    std::string histName = "Time_" + std::to_string(i);
    std::string histTitle = "Timing Distribution of Nucleon " + std::to_string(i);

    Time[i] = new TH1F(histName.c_str(), "DM Particle Time of Flight; Time [s]; Number of entries", 100,  300, 400);
    Time[i]->SetLineColor(colors[i]);
    Time[i]->SetLineWidth(2);

    //for (const auto& ev : allData[i]) {
    for (size_t j = 1; j < allData[i].size(); ++j) {
      const auto& prev_ev = allData[i][j - 1]; // Supposed to grab the DM particle energy
      const auto& ev = allData[i][j]; // Supposed to grab the DM Particle position on the interaction with argon
            
      
      if (ev.pdgCode != 18 || ev.recoilDM != 1) continue; //This ensures no repeats and using the correct values
      std::cout << "Prev: " << prev_ev.pdgCode << " " << prev_ev.recoilDM << " " <<  prev_ev.eventNum << "   Current: " << ev.pdgCode << " " << ev.recoilDM << " "  <<ev.eventNum << std::endl;
      double tof = ev.t - prev_ev.t;
      
      Time[i]->Fill(tof); 
    }

    if (i == 0)
      Time[i]->Draw();
    else
      Time[i]->Draw("SAME");

    legend->AddEntry(Time[i], legendNames[i].c_str(), "l");
  }

  legend->Draw();
  c6->Update();

  return 0;
}


int DMPrism(const std::vector<Data>* allData){
  gStyle->SetOptStat(0);
  TCanvas* c6[12];
  std::string titleNames[12] = {"Epsilon=1e-2 | Mass=3e-2", "Epsilon=1e-2 | Mass=3e-1", "Epsilon=1e-2 | Mass=3e-0" ,"Epsilon=1e-3 | Mass=3e-2" ,"Epsilon=1e-3 | Mass=3e-1", "Epsilon=1e-3 | Mass=3e-0" ,"Epsilon=1e-4 | Mass=3e-2", "Epsilon=1e-4 | Mass=3e-1", "Epsilon=1e-4 | Mass=3e-0","Epsilon=1e-5 | Mass=3e-2" ,"Epsilon=1e-5 | Mass=3e-1","Epsilon=1e-5 | Mass=3e-0"};
  for(int i=0; i < 12; i++){
    std::string canvasName = "c6_" +  titleNames[i];
    c6[i]= new TCanvas(canvasName.c_str(), canvasName.c_str() , 800, 600);
    c6[i]->Divide(2,1);
  }
  
  TH1F* Energy[12][7];
  TH2D* Position[12];

  
  
  int colors[7] = {kRed+1, kBlue+2, kGreen+2, kCyan+1, kOrange+7, kYellow+1, kViolet+1};
  std::string theta[7] = {"[0.0, 0.2]","[0.2, 0.4]","[0.4, 0.6]","[0.6, 0.8]","[0.8, 1.0]","[1.0, 1.2]","[1.2, 1.4]" }; 
  double thetaBounds[8] = {0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4};

  std::string neutrinoFile = "/nfs/disk1/users/mdubnowski/scp_GPVM/Spectra.root";
  TH1D* NeutrinoEnergy[7];
  for (int i =0; i< 7; i++){
    NeutrinoEnergy[i] = getHistogramFromFile(neutrinoFile,Form("Neutrino Energy Theta %s", theta[i].c_str()));
    
  }
  
  
  for (int i = 0; i < 12; i++) {
    Position[i] = new TH2D(titleNames[i].c_str(), "PRISM Position; X Position [m]; Y Position [m]" ,100, -250, 250, 100, -250.0, 250 );
    
    for (int t=0 ; t< 7; t++){
      std::string histName = "Energy_" + std::to_string(i) + theta[t];
      std::string histTitle = "Prism Energy " + std::to_string(i) + theta[t];
      Energy[i][t] = new TH1F(histName.c_str(), "Dark Matter Particle Energy at Different Angles; Kinetic Energy [GeV]; Area Normalized Events ", 30,  0.0, 6.);
      Energy[i][t]->SetLineColor(colors[t]);
      Energy[i][t]->SetLineWidth(2); 
    }
    
    //for (const auto& ev : allData[i]) {
    //Because the DM initial position is given at x,y,z = 0,0,0 we use the recoil DM particle position and the DM particle energy
    for (size_t j = 1; j < allData[i].size(); ++j) {
      const auto& prev_ev = allData[i][j - 1]; // Supposed to grab the DM particle energy
      const auto& ev = allData[i][j]; // Supposed to grab the DM Particle position on the interaction with argon
            
      
      if (ev.pdgCode != 18 || ev.recoilDM != 1) continue; //This ensures no repeats and using the correct values
      std::cout << prev_ev.pdgCode<< " " <<  prev_ev.eventNum << "   " << ev.pdgCode << " "  <<ev.eventNum << std::endl;
      double thet = atan(sqrt((ev.x+74.)*(ev.x+74.) + ev.y * ev.y) / (ev.z + 10500))* (180.0 / 3.1415926);
      std::cout << ev.x <<", " << ev.y << ", " << ev.z + 10500 << " --> Theta: " << thet << std::endl;
      
      for (int j= 0; j<7; j++){
	if(j == 1 || j==2 || j==4 ||j==5) continue; //only fill certain theta bands
	
	if(thet < thetaBounds[j+1] && thet >= thetaBounds[j]){
	  Energy[i][j]->Fill(prev_ev.KE);
	  Position[i]->Fill(ev.x, ev.y);
	}
      }

      //if( (thet>=0.0 && thet < 0.2) || (thet>=0.4 && thet < 0.6) ||(thet>=0.8 && thet < 1.0) ||(thet>=1.2 && thet < 1.4) ){ // construct the PRISM bullseye
      //Position[i]->Fill(ev.x, ev.y);
	//}
    }
 

    
    c6[i]->cd(1);
    gPad->SetLeftMargin(0.15);
    
    //c6[i]->SetTitle(titleNames[i].c_str());
    TLegend* legend = new TLegend(0.7, 0.6, 0.9, 0.9);
    for (int t=0; t<7; t++){
      if(t == 1 || t==2 || t==4 ||t==5) continue; //only fill certain theta bands
      
      if(Energy[i][t]->Integral() != 0.0) Energy[i][t]->Scale(1.0 / Energy[i][t]->Integral());

      if (t == 0){
	Energy[i][t]->GetYaxis()->SetRangeUser(0, 1.2*Energy[i][t]->GetMaximum());
	Energy[i][t]->Draw("HIST");
      }
      else{
	Energy[i][t]->Draw("HIST SAME");
      }
      legend->AddEntry(Energy[i][t], theta[t].c_str(), "l");
    }
    

    legend->Draw();
    c6[i]->Update();

    c6[i]->cd(2);
    
    Position[i]->Draw("colz");
   
    c6[i]->Update();

    std::string SaveNames[12] = {"Epsilon1e-2_Mass3e-2", "Epsilon1e-2_Mass3e-1", "Epsilon1e-2_Mass3e-0" ,"Epsilon1e-3_Mass3e-2" ,"Epsilon1e-3_Mass3e-1", "Epsilon1e-3_Mass3e-0" ,"Epsilon1e-4_Mass=3e-2", "Epsilon1e-4_Mass=3e-1", "Epsilon1e-4_Mass=3e-0","Epsilon1e-5_Mass=3e-2" ,"Epsilon1e-5_Mass3e-1","Epsilon1e-5_Mass3e-0"};
    c6[i]->SaveAs(Form("Events/Exclusion12/%s.pdf", SaveNames[i].c_str()));
  }
  return 0;
}


int DMTiming (const std::vector<Data>* allData){ //Changing the DM particle mass
  gStyle->SetOptStat(0);
  // Define colors for 39 histograms in rainbow gradient
// Define colors for 39 histograms in rainbow gradient (red to blue)
int colors[39] = {    TColor::GetColor(255, 0, 0),    TColor::GetColor(255, 20, 0),    TColor::GetColor(255, 40, 0),    TColor::GetColor(255, 60, 0),   TColor::GetColor(255, 80, 0),    TColor::GetColor(255, 100, 0),    TColor::GetColor(255, 120, 0),    TColor::GetColor(255, 140, 0),    TColor::GetColor(255, 160, 0),    TColor::GetColor(255, 180, 0),    TColor::GetColor(255, 200, 0),    TColor::GetColor(255, 220, 0),    TColor::GetColor(255, 240, 0),    TColor::GetColor(255, 255, 0),    TColor::GetColor(230, 255, 0),    TColor::GetColor(210, 255, 0),    TColor::GetColor(190, 255, 0),    TColor::GetColor(170, 255, 0),    TColor::GetColor(150, 255, 0),    TColor::GetColor(130, 255, 0),    TColor::GetColor(110, 255, 0),   TColor::GetColor(90, 255, 0),    TColor::GetColor(70, 255, 0),    TColor::GetColor(50, 255, 0),    TColor::GetColor(30, 255, 0),    TColor::GetColor(0, 255, 0),     TColor::GetColor(0, 255, 30),    TColor::GetColor(0, 255, 60),    TColor::GetColor(0, 255, 90),    TColor::GetColor(0, 255, 120),    TColor::GetColor(0, 255, 150),    TColor::GetColor(0, 255, 180),    TColor::GetColor(0, 255, 210),    TColor::GetColor(0, 255, 240),    TColor::GetColor(0, 240, 255),    TColor::GetColor(0, 210, 255),    TColor::GetColor(0, 180, 255),    TColor::GetColor(0, 150, 255),    TColor::GetColor(0, 0, 255)   };

//int colors[39] = {    TColor::GetColor(153, 0, 0),    TColor::GetColor(178, 34, 34),    TColor::GetColor(128, 0, 0),    TColor::GetColor(139, 0, 0),    TColor::GetColor(165, 42, 42),    TColor::GetColor(184, 63, 39),    TColor::GetColor(204, 85, 0),    TColor::GetColor(150, 75, 0),    TColor::GetColor(153, 102, 0),    TColor::GetColor(128, 128, 0),    TColor::GetColor(107, 142, 35),    TColor::GetColor(85, 107, 47),    TColor::GetColor(34, 139, 34),    TColor::GetColor(0, 100, 0),    TColor::GetColor(0, 128, 0),    TColor::GetColor(0, 105, 62),    TColor::GetColor(0, 128, 128),   TColor::GetColor(0, 139, 139),    TColor::GetColor(47, 79, 79),    TColor::GetColor(25, 100, 126),    TColor::GetColor(0, 0, 128),    TColor::GetColor(0, 0, 139),    TColor::GetColor(0, 0, 205),    TColor::GetColor(65, 105, 225),    TColor::GetColor(75, 0, 130),    TColor::GetColor(106, 90, 205),    TColor::GetColor(123, 104, 238),    TColor::GetColor(138, 43, 226),    TColor::GetColor(148, 0, 211),    TColor::GetColor(128, 0, 128),    TColor::GetColor(139, 0, 139),    TColor::GetColor(153, 50, 204),    TColor::GetColor(199, 21, 133),    TColor::GetColor(176, 48, 96),    TColor::GetColor(188, 63, 68),    TColor::GetColor(165, 83, 83),    TColor::GetColor(70, 70, 70),    TColor::GetColor(100, 86, 75),    TColor::GetColor(112, 66, 20)};



  std::string legendNames[39] = {    "m_{#chi} = 5.00e-01 [GeV]",    "m_{#chi} = 4.87e-01 [GeV]",    "m_{#chi} = 4.74e-01 [GeV]",    "m_{#chi} = 4.62e-01 [GeV]",    "m_{#chi} = 4.49e-01 [GeV]",    "m_{#chi} = 4.36e-01 [GeV]",    "m_{#chi} = 4.23e-01 [GeV]",    "m_{#chi} = 4.10e-01 [GeV]",    "m_{#chi} = 3.98e-01 [GeV]",    "m_{#chi} = 3.85e-01 [GeV]",    "m_{#chi} = 3.72e-01 [GeV]",   "m_{#chi} = 3.59e-01 [GeV]",    "m_{#chi} = 3.46e-01 [GeV]",    "m_{#chi} = 3.34e-01 [GeV]",    "m_{#chi} = 3.21e-01 [GeV]",    "m_{#chi} = 3.08e-01 [GeV]",    "m_{#chi} = 2.95e-01 [GeV]",    "m_{#chi} = 2.82e-01 [GeV]",    "m_{#chi} = 2.70e-01 [GeV]",    "m_{#chi} = 2.57e-01 [GeV]",    "m_{#chi} = 2.44e-01 [GeV]",    "m_{#chi} = 2.31e-01 [GeV]",    "m_{#chi} = 2.19e-01 [GeV]",    "m_{#chi} = 2.06e-01 [GeV]",    "m_{#chi} = 1.93e-01 [GeV]",    "m_{#chi} = 1.80e-01 [GeV]",    "m_{#chi} = 1.67e-01 [GeV]",    "m_{#chi} = 1.55e-01 [GeV]",    "m_{#chi} = 1.42e-01 [GeV]",    "m_{#chi} = 1.29e-01 [GeV]",    "m_{#chi} = 1.16e-01 [GeV]",    "m_{#chi} = 1.03e-01 [GeV]",    "m_{#chi} = 9.06e-02 [GeV]",    "m_{#chi} = 7.78e-02 [GeV]",    "m_{#chi} = 6.50e-02 [GeV]",    "m_{#chi} = 5.22e-02 [GeV]",    "m_{#chi} = 3.94e-02 [GeV]",    "m_{#chi} = 2.66e-02 [GeV]",    "m_{#chi} = 1.38e-02 [GeV]"};
  
  TLegend* legend = new TLegend(0.7, 0.6, 1.0, 1.0);
  TH2D* TimeVsZ[40];
  TH1D* Time[40];
  
  TCanvas* c[8];
  TCanvas* cAll = new TCanvas("cAll", "Timing", 800, 600);
  
  for (int i =0; i< 40; i++){ 
    TimeVsZ[i]= new TH2D("TimeVsZ", "TimeVsZ; Time [ns]; Z Coordinate [cm]", 100, 330,500, 100,  -100, 600);
    Time[i] = new TH1D("Time", "Time of DM; Time [ns]; Events",50, 345,380 );
    
    for (size_t j = 1; j < allData[i].size(); ++j) {
      const auto& prev_ev = allData[i][j - 1]; // Supposed to grab the DM particle energy
      const auto& ev = allData[i][j]; // Supposed to grab the DM Particle position on the interaction with argon
      
      if (ev.pdgCode != 18 || ev.recoilDM != 1) continue;

      double p = sqrt(ev.px*ev.px + ev.py*ev.py + ev.pz*ev.pz);
      double timeCorrection = ev.z * ev.E / (p * 30000000000.0)* 1000000000. ; // note c is in cm/s

      //std::cout << "Time Correction: " << timeCorrection << " Time: " << ev.t << " Distance: " << ev.z<< std::endl;
      double time = ev.t - timeCorrection;
      
      TimeVsZ[i]->Fill(time, ev.z);
      //TimeVsZ[i]->Fill(ev.t, ev.z);
      Time[i]->Fill(time);
    }
    if(i%5 == 0){
      //c[i / 5] = new TCanvas(Form("c_%d",i),Form("c_%d",i), 800, 600);
      
      //c[i/5]->Draw();
      //TimeVsZ[i]->Draw("colz");
    }

    
    
   
  }

  cAll->cd();
  //cAll->SetLogy();
  
  double maxY =0.0;
  for (int i=0; i<39; i++){
    //if (Time[i]->Integral() != 0 ) Time[i]->Scale(1.0 / Time[i]->Integral());
    if (Time[i]->Integral() != 0 ) Time[i]->Scale(1.0 / 1.0);
    if (Time[i]->GetMaximum() > maxY) maxY = Time[i]->GetMaximum();
  }
  
  //for (int i=0; i< 39; i++){
  for(int i = 38; i>=0; i--){
    if (i%5 !=0) continue;
    Time[i]->SetLineColor(colors[i]);
    Time[i]->SetLineWidth(3);
    //Time[i]->SetFillColor(colors[i]);
    Time[i]->GetYaxis()->SetRangeUser(0.000001, 1.1*maxY);
    
    if (i==35) Time[i]->Draw("HIST");
    else Time[i]->Draw("HIST SAME");
    legend->AddEntry(Time[i], legendNames[i].c_str(), "l");
  }
  legend->Draw();
  
  
  return 0;
}




int readEventData(){
  

  std::string file = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/events_es_mv_0.12.hepevt";
  std::string filename[12];
  filename[0] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-02_3.00e-02.dat";
  filename[1] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-02_3.00e-01.dat";
  filename[2] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-02_3.00e+00.dat";
  filename[3] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-03_3.00e-02.dat";
  filename[4] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-03_3.00e-01.dat";
  filename[5] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-03_3.00e+00.dat";
  filename[6] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-04_3.00e-02.dat";
  filename[7] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-04_3.00e-01.dat";
  filename[8] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-04_3.00e+00.dat";
  filename[9] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-05_3.00e-02.dat";
  filename[10] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-05_3.00e-01.dat";
  filename[11] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion12/events_1.00e-05_3.00e+00.dat";





 

  std::string DM_TimingFiles[40];
  DM_TimingFiles[0] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_5.00e-01.dat"; 
  DM_TimingFiles[1] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_4.74e-01.dat"; 
  DM_TimingFiles[2] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_4.87e-01.dat"; 
  DM_TimingFiles[3] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_4.62e-01.dat"; 
  DM_TimingFiles[4] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_4.49e-01.dat"; 
  DM_TimingFiles[5] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_4.36e-01.dat"; 
  DM_TimingFiles[6] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_4.23e-01.dat"; 
  DM_TimingFiles[7] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_4.10e-01.dat"; 
  DM_TimingFiles[8] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.98e-01.dat"; 
  DM_TimingFiles[9] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.85e-01.dat"; 
  DM_TimingFiles[10] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.72e-01.dat"; 
  DM_TimingFiles[11] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.59e-01.dat"; 
  DM_TimingFiles[12] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.46e-01.dat"; 
  DM_TimingFiles[13] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.34e-01.dat"; 
  DM_TimingFiles[14] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.21e-01.dat"; 
  DM_TimingFiles[15] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.08e-01.dat"; 
  DM_TimingFiles[16] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.95e-01.dat"; 
  DM_TimingFiles[17] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.82e-01.dat"; 
  DM_TimingFiles[18] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.70e-01.dat"; 
  DM_TimingFiles[19] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.57e-01.dat";  
  DM_TimingFiles[20] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.44e-01.dat"; 
  DM_TimingFiles[21] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.31e-01.dat"; 
  DM_TimingFiles[22] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.19e-01.dat"; 
  DM_TimingFiles[23] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.06e-01.dat"; 
  DM_TimingFiles[24] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.93e-01.dat"; 
  DM_TimingFiles[25] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.80e-01.dat"; 
  DM_TimingFiles[26] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.67e-01.dat"; 
  DM_TimingFiles[27] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.55e-01.dat"; 
  DM_TimingFiles[28] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.42e-01.dat"; 
  DM_TimingFiles[29] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.29e-01.dat"; 
  DM_TimingFiles[30] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.16e-01.dat"; 
  DM_TimingFiles[31] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.03e-01.dat"; 
  DM_TimingFiles[32] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_9.06e-02.dat"; 
  DM_TimingFiles[33] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_7.78e-02.dat"; 
  DM_TimingFiles[34] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_6.50e-02.dat"; 
  DM_TimingFiles[35] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_5.22e-02.dat"; 
  DM_TimingFiles[36] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_3.94e-02.dat"; 
  DM_TimingFiles[37] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_2.66e-02.dat"; 
  DM_TimingFiles[38] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.38e-02.dat"; 
  //DM_TimingFiles[39] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion13/events_1.00e-03_1.00e-03.dat"; 
  
  std::vector<Data> data;
  //readData(DM_TimingFiles[35], data);
  //analyzeData(data);

  std::vector<Data> Alldata[12];
  std::vector<Data> DM_Data[40];
  
  for( int i=0; i<12; i++){
    //readData(filename[i], Alldata[i]);
  }
  
  for(int i=0; i<39; i++){
    //readData(DM_TimingFiles[i], DM_Data[i]);
  }

  std::string newDataFiles[10];
  newDataFiles[0] = "/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion14/events_6.24e-03_1.92e-01.dat";
  readData(newDataFiles[0], DM_Data[0]);

  analyzeData(DM_Data[0]);
  //analyzeData(DM_Data[8]);
  //analyzeData(DM_Data[18]);
  //analyzeData(DM_Data[28]);
  //analyzeData(DM_Data[38]);
  
  //energySpectra(Alldata);
  //Time(Alldata);

  //DMPrism(Alldata);
  //DMTiming(DM_Data);


  std::string neutrinoFile = "/nfs/disk1/users/mdubnowski/scp_GPVM/Spectra.root";
  
  //listHistogramsInFile( neutrinoFile);
    

  
  return 0;
}

