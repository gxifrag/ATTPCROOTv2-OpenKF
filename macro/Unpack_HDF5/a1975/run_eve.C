// unpackDir: folder of the reco file. Run 106 without the 159 hot pads (4 Dec 2026):
//   root -l 'run_eve.C("run_0106_reco","/home/georgina/Research/PhD/a1975_analysis_KF/pp/outputs/checks/hot_pads_test/noHot/")'
void run_eve(TString InputDataFileName = "run_0106_reco",
             TString unpackDir = "/home/georgina/Research/PhD/a1975_analysis_KF/pp/outputs/checks/zedges/raw/")
{
   TString InputDataFile = unpackDir + InputDataFileName + ".root";

   TString OutputDataFile = InputDataFileName + ".reco_display.root";

   TString dir = getenv("VMCWORKDIR");
   TString geoFile = "ATTPC_H300torr_RT_geomanager.root";
   TString mapFile = "ANL2023.xml";

   TString InputDataPath = InputDataFile;
   TString OutputDataPath = OutputDataFile;
   TString GeoDataPath = dir + "/geometry/" + geoFile;
   TString mapDir = dir + "/scripts/" + mapFile;

   FairRunAna *fRun = new FairRunAna();
   FairRootFileSink *sink = new FairRootFileSink(OutputDataFile);
   FairFileSource *source = new FairFileSource(InputDataFile);
   fRun->SetSource(source);
   fRun->SetSink(sink);
   fRun->SetGeomFile(GeoDataPath);

   FairRuntimeDb *rtdb = fRun->GetRuntimeDb();
   FairParRootFileIo *parIo1 = new FairParRootFileIo();
   // parIo1->open("param.dummy.root");
   rtdb->setFirstInput(parIo1);

   auto fMap = std::make_shared<AtTpcMap>();
   fMap->ParseXMLMap(mapDir.Data());
   AtEventManager *eveMan = new AtEventManager();
   AtEventDrawTask *eve = new AtEventDrawTask();
   eve->SetMap(fMap);
   eve->Set3DHitStyleBox();
   eve->SetMultiHit(100); // Set the maximum number of multihits in the visualization
   eve->SetSaveTextData();

   eveMan->AddTask(eve);
   eveMan->Init();
}
