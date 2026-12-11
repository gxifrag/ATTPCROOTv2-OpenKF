#include "AtFitterTask.h"

#include "AtDigiPar.h"
#include "AtEvent.h"
#include "AtFitMetadata.h"
#include "AtFitter.h"
#include "AtParsers.h"
#include "AtPatternEvent.h"
#include "AtRawEvent.h"
#include "AtTrackingEvent.h"

#include <FairLogger.h>
#include <FairRootManager.h>
#include <FairRun.h>
#include <FairRuntimeDb.h>
#include <FairTask.h>

#include <TClonesArray.h>
#include <TObject.h>

#include <algorithm>
#include <iostream>

class AtTrack;
class AtFittedTrack;

AtFitterTask::AtFitterTask(std::unique_ptr<EventFit::AtFitter> fitter)
   : fInputBranchName("AtPatternEvent"), fOutputBranchName("AtTrackingEvent"), fIsPersistence(kFALSE),
     fTrackingEventArray(TClonesArray("AtTrackingEvent", 1)), fFitter(std::move(fitter)), fRawEventBranchName(""),
     fEventBranchName(""), fFitMetadataBranchName(""), fFitMetadataArray(TClonesArray("AtFitMetadata", 1))
{
}

void AtFitterTask::SetPersistence(Bool_t value)
{
   fIsPersistence = value;
}

void AtFitterTask::SetInputBranch(TString branchName)
{
   fInputBranchName = branchName;
}

void AtFitterTask::SetOutputBranch(TString branchName)
{
   fOutputBranchName = branchName;
}

void AtFitterTask::SetRawEventBranch(TString branchName)
{
   fRawEventBranchName = branchName;
}

void AtFitterTask::SetEventBranch(TString branchName)
{
   fEventBranchName = branchName;
}

void AtFitterTask::SetFitMetadataBranch(TString branchName)
{
   fFitMetadataBranchName = branchName;
   fSaveFitMetadata = true;
}

InitStatus AtFitterTask::Init()
{
   FairRootManager *ioMan = FairRootManager::Instance();
   if (ioMan == nullptr) {
      LOG(error) << "Cannot find RootManager!";
      return kERROR;
   }

   fPatternEventArray = dynamic_cast<TClonesArray *>(ioMan->GetObject(fInputBranchName));
   if (fPatternEventArray == nullptr) {
      LOG(error) << "Cannot find AtPatternEvent array!";
      return kERROR;
   }

   ioMan->Register(fOutputBranchName, "AtTPC", &fTrackingEventArray, fIsPersistence);
   ioMan->Register(fFitMetadataBranchName, "AtTPC", &fFitMetadataArray, fIsPersistence && fSaveFitMetadata);

   fRawEventArray = dynamic_cast<TClonesArray *>(ioMan->GetObject(fRawEventBranchName));
   if (fRawEventArray == nullptr) {
      LOG(info) << "AtRawEvent branch name was not set. No AtRawEvent will be passed to the fitter.";
   }

   fEventArray = dynamic_cast<TClonesArray *>(ioMan->GetObject(fEventBranchName));
   if (fEventArray == nullptr) {
      LOG(info) << "AtEvent branch name was not set. No AtEvent will be passed to the fitter.";
   }

   return kSUCCESS;
}

void AtFitterTask::SetParContainers()
{
   LOG(debug) << "SetParContainers of AtFitterTask";

   FairRun *run = FairRun::Instance();
   if (!run)
      LOG(fatal) << "No analysis run!";

   FairRuntimeDb *db = run->GetRuntimeDb(); // NOLINT
   if (!db)
      LOG(fatal) << "No runtime database!";

   fPar = (AtDigiPar *)db->getContainer("AtDigiPar"); // NOLINT
   if (!fPar)
      LOG(fatal) << "AtDigiPar not found!!";
}

void AtFitterTask::Exec(Option_t *option)
{
   // Clear the output FIRST. If the event has no pattern event and we returned before clearing, the
   // output arrays would still hold the previous event's fit, and FairRoot would write that copy again
   // for this event (seen as duplicated tracks in events left without hits once noisy pads are inhibited).
   fTrackingEventArray.Delete();
   fFitMetadataArray.Delete();

   if (fPatternEventArray->GetEntriesFast() == 0)
      return;

   // If there is AtRawEvent available, get it so it can be passed to the fitter.
   AtRawEvent *rawEvent = nullptr;
   if (fRawEventArray)
      rawEvent = dynamic_cast<AtRawEvent *>(fRawEventArray->At(0));

   // If there is AtEvent available, get it so it can be passed to the fitter.
   AtEvent *event = nullptr;
   if (fEventArray)
      event = dynamic_cast<AtEvent *>(fEventArray->At(0));

   auto trackingEvent = dynamic_cast<AtTrackingEvent *>(fTrackingEventArray.ConstructedAt(0));
   auto fitMetadata = dynamic_cast<AtFitMetadata *>(fFitMetadataArray.ConstructedAt(0));

   AtPatternEvent *patternEvent = dynamic_cast<AtPatternEvent *>(fPatternEventArray->At(0));
   std::vector<AtTrack> &tracks = patternEvent->GetTrackCand();

   // Carry the event identifier from the pattern event to the tracking event. Without this the
   // fitted output has no way to say WHICH event it came from, so every downstream join on
   // (run, event, trackID) has to fall back on the tree index -- which is wrong whenever the
   // fitter ran on a pre-gated file, because that file contains only the passing events and
   // renumbers them from zero. Symptom: after a gated fit only 7.9 % of tracks could be matched
   // back to their ion-chamber value, and a viewer's default multiplicity cut then silently
   // discarded 92 % of the sample.
   trackingEvent->SetEventID(patternEvent->GetEventID());

   std::cout << "\r Fitting event " << fEventCnt << " (" << tracks.size() << " tracks)..." << std::flush;

   fFitter->FitEvent(trackingEvent, patternEvent, fitMetadata, rawEvent, event);

   auto &fittedTracks = trackingEvent->GetFittedTracks();

   std::cout << "\r Event " << fEventCnt << ": " << fittedTracks.size() << "/" << tracks.size()
             << " tracks fitted       " << std::endl;

   ++fEventCnt;
}
