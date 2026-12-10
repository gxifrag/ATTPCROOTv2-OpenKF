#include "AtPulse.h"
// IWYU pragma: no_include <ext/alloc_traits.h>

#include "AtContainerManip.h"
#include "AtDigiPar.h"
#include "AtElectronicResponse.h"
#include "AtMap.h" // for AtMap, AtMap::InhibitType, AtMap::...
#include "AtPad.h"
#include "AtPadArray.h"
#include "AtPadBase.h" // for AtPadBase
#include "AtRawEvent.h"
#include "AtSimulatedPoint.h"

#include <FairLogger.h> // for Logger, LOG

#include <Math/Point2D.h>
#include <Math/Point2Dfwd.h> // for XYPoint
#include <Rtypes.h>          // for Int_t
#include <TAxis.h>
#include <TMath.h> // for Gamma, Sqrt

#include <array>
#include <TRandom.h>
#include <TString.h> // for TString

#include <utility> // for move

using XYPoint = ROOT::Math::XYPoint;
AtPulse::AtPulse(AtMapPtr map, ResponseFunc response) : fMap(map), fResponse(response) // NOLINT
{
   // Make sure the pad plane is generated so we can just access it for reading info (ie multiple threads will not be
   // trying to create the underlying TH2poly.
   fMap->GeneratePadPlane();
}

AtPulse::AtPulse(const AtPulse &other)
   : fMap(other.fMap), fEventID(other.fEventID), fGain(other.fGain), fLowGainFactor(other.fLowGainFactor),
     fGETGain(other.fGETGain), fPeakingTime(other.fPeakingTime), fTBTime(other.fTBTime), fNumTbs(other.fNumTbs),
     fTBEntrance(other.fTBEntrance), fTBPadPlane(other.fTBPadPlane), fTBPadPlaneExact(other.fTBPadPlaneExact),
     fResponse(other.fResponse),
     fUseFastGain(other.fUseFastGain), fNoiseSigma(other.fNoiseSigma), fNoiseAllPads(other.fNoiseAllPads),
     fNoiseKeepThreshold(other.fNoiseKeepThreshold), fSaveCharge(other.fSaveCharge),
     fDoConvolution(other.fDoConvolution), fADCCeiling(other.fADCCeiling), fAvgGainDeviation(other.fAvgGainDeviation)
{

   // For reasons unknown, copying the historgam from other (calling copy constructor) causes a huge performance hit.
   // Recreating from scratch does not.
   fPadCharge.resize(fMap->GetNumPads());
   for (Int_t padS = 0; padS < fMap->GetNumPads(); padS++) {
      auto maxTime = fTBTime * fNumTbs; // maxTime in ns
      fPadCharge[padS] =
         std::make_unique<TH1F>(TString::Format("%d", padS), TString::Format("%d", padS), fNumTbs, 0, maxTime);
      fPadCharge[padS]->SetDirectory(nullptr);
   }

   fPadsWithCharge = other.fPadsWithCharge;
   fGainFunc = (other.fGainFunc) ? std::make_unique<TF1>(*other.fGainFunc) : nullptr;
}

AtRawEvent AtPulse::GenerateEvent(std::vector<SimPointPtr> &vec)
{
   auto vecPtr = ContainerManip::GetPointerVector(vec);
   return GenerateEvent(vecPtr);
}

AtRawEvent AtPulse::GenerateEvent(std::vector<AtSimulatedPoint *> &vec)
{
   // Reset the list of historgrams with charge info.
   Reset();

   // Fill the charge histogram and apply the
   int numFilled = 0;
   for (auto &point : vec)
      numFilled += AssignElectronsToPad(point);
   LOG(info) << "Skipped " << (double)(vec.size() - numFilled) / vec.size() * 100 << "% of " << vec.size()
             << " points.";

   AtRawEvent ret;
   for (auto padNum : fPadsWithCharge) {
      AtPad *pad = ret.AddPad(padNum);
      FillPad(*pad, *fPadCharge[padNum]);
   }

   // Detector-wide baseline noise: add pure-noise traces to instrumented pads that saw no
   // signal, so noise fluctuations crossing the PSA threshold reproduce the background spray
   // seen in real data. Gated so default behaviour (signal-only) is unchanged.
   if (fNoiseSigma != 0 && fNoiseAllPads) {
      int nPads = fMap->GetNumPads();
      std::array<double, 512> tr{};
      for (int padNum = 0; padNum < nPads; ++padNum) {
         if (fPadsWithCharge.find(padNum) != fPadsWithCharge.end())
            continue;
         if (fMap->IsInhibited(padNum) == AtMap::InhibitType::kTotal)
            continue;
         // Generate a pure baseline-noise trace (ADC units, consistent with ApplyNoise).
         double mx = -1e300;
         for (int i = 0; i < fNumTbs; ++i) {
            double v = gRandom->Gaus(0, fNoiseSigma);
            tr[i] = v;
            if (v > mx)
               mx = v;
         }
         // Discard pads that cannot cross threshold (they'd yield no PSA hit anyway) to save disk.
         if (fNoiseKeepThreshold > 0 && mx < fNoiseKeepThreshold)
            continue;
         AtPad *pad = ret.AddPad(padNum);
         pad->SetValidPad(true);
         pad->SetPadCoord(fMap->CalcPadCenter(padNum));
         pad->SetPedestalSubtracted(true);
         for (int i = 0; i < fNumTbs; ++i)
            pad->SetADC(i, tr[i]);
      }
   }
   return ret;
}

void AtPulse::FillPad(AtPad &pad, TH1F &hist)
{
   auto axis = hist.GetXaxis();
   double binWidth = axis->GetBinWidth(10);
   auto charge = std::make_unique<AtPadArray>();

   for (int kk = 1; kk <= fNumTbs; ++kk) {
      double nEle = hist.GetBinContent(kk);
      if (nEle > 0) {
         // Scale the saved charge down so its closer to reco
         charge->SetArray(kk - 1, nEle * fGETGain * fResponse(pad.GetPadNum(), fPeakingTime));
         // charge->SetArray(kk - 1, nEle);
         if (!fDoConvolution) {
            pad.SetADC(kk - 1, 0);
            continue;
         }

         // Do the convolution
         for (int nn = kk - 1; nn < fNumTbs; ++nn) {
            double binCenter = axis->GetBinCenter(kk);
            double time = ((double)nn + 0.5) * binWidth - binCenter;
            double newADC = pad.GetADC(nn) + nEle * fResponse(pad.GetPadNum(), time);
            pad.SetADC(nn, newADC);
         }
      }
   }

   pad.SetValidPad(true);
   pad.SetPadCoord(fMap->CalcPadCenter(pad.GetPadNum()));
   pad.SetPedestalSubtracted(true);
   if (fSaveCharge)
      pad.AddAugment("Q", std::move(charge));

   ApplyNoise(pad);
}

void AtPulse::ApplyNoise(AtPad &pad)
{
   // Scale the signal to ADC units, then add zero-mean gaussian baseline noise (additive,
   // not multiplicative). On empty (noise-only) pads the signal is 0, so this leaves a pure
   // baseline-noise trace whose fluctuations can cross the PSA threshold -> spurious hits.
   for (int i = 0; i < fNumTbs; ++i) {
      double adc = pad.GetADC(i) * fGETGain;
      if (fNoiseSigma != 0)
         adc += gRandom->Gaus(0, fNoiseSigma);
      if (fADCCeiling > 0 && adc > fADCCeiling)
         adc = fADCCeiling;
      pad.SetADC(i, adc);
   }
}

void AtPulse::Reset()
{
   for (auto padNum : fPadsWithCharge)
      fPadCharge[padNum]->Reset();
   fPadsWithCharge.clear();
}
void AtPulse::SetParameters(const AtDigiPar *fPar)
{

   fGain = fPar->GetGain();
   fGETGain = fPar->GetGETGain();                    // Get the electronics gain in fC
   fGETGain = 1.602e-19 * 4096 / (fGETGain * 1e-15); // Scale to gain and correct for ADC
   fPeakingTime = fPar->GetPeakingTime() / 1000.;    // in us
   fTBTime = fPar->GetTBTime() / 1000.;              // in us

   fTBEntrance = fPar->GetTBEntrance();
   fTBPadPlaneExact = fTBEntrance - fPar->GetZPadPlane() / 10. / fTBTime / fPar->GetDriftVelocity();
   fTBPadPlane = fTBPadPlaneExact; // truncated, as before (bin bookkeeping only)

   fGainFunc = std::make_unique<TF1>(
      "gain", "pow([1]+1,[1]+1)/ROOT::Math::tgamma([1]+1)*pow((x/[0]),[1])*exp(-([1]+1)*(x/[0]))", 0,
      fGain * 5); // Polya distribution of gain
   fGainFunc->SetParameter(0, fGain);
   fGainFunc->SetParameter(1, 1);

   auto b = fGainFunc->GetParameter(1);
   fAvgGainDeviation = fGain / (b + 1);
   fAvgGainDeviation *=
      TMath::Sqrt(TMath::Gamma(b + 3) / TMath::Gamma(b + 1) -
                  TMath::Gamma(b + 2) * TMath::Gamma(b + 2) / TMath::Gamma(b + 1) / TMath::Gamma(b + 1));

   LOG(info) << "Gain: " << fGain;
   LOG(info) << "GETGain: " << fGETGain;
   LOG(info) << "Peaking time: " << fPeakingTime;
   LOG(info) << "TB Time: " << fTBTime;
   LOG(info) << "TB entrance: " << fTBEntrance;
   LOG(info) << "TB Pad Plane: " << fTBPadPlaneExact << " (integer " << fTBPadPlane << ")";

   // Create all of the historgrmas
   fPadCharge.resize(fMap->GetNumPads());
   for (Int_t padS = 0; padS < fMap->GetNumPads(); padS++) {
      auto maxTime = fTBTime * fNumTbs; // maxTime in ns
      fPadCharge[padS] =
         std::make_unique<TH1F>(TString::Format("%d", padS), TString::Format("%d", padS), fNumTbs, 0, maxTime);
      fPadCharge[padS]->SetDirectory(nullptr);
   }

   // If there is not a response function create a default one
   if (fResponse == nullptr)
      fResponse = ElectronicResponse::AtNominalResponse(fPeakingTime);
}

/**
 * Assign electons to pad and apply the gain from the umegas (including gain reduction from smartzap)
 * Returns if we were able to add the point to a pad.
 */
bool AtPulse::AssignElectronsToPad(AtSimulatedPoint *point)
{
   if (point == nullptr)
      return false;

   auto coord = point->GetPosition();
   auto eTime = coord.z() + fTBPadPlaneExact * fTBTime; // us (exact pad-plane TB, not the truncated int)
   auto charge = point->GetCharge();               // number of electrons
   auto pos = XYPoint(coord.X(), coord.Y());

   int padNum = fMap->GetPadNum(pos);
   if (padNum < 0 || padNum >= fMap->GetNumPads())
      return false;

   double gain = GetGain(padNum, charge);
   if (gain == 0)
      return false;

   fPadCharge[padNum]->Fill(eTime, gain * charge);
   fPadsWithCharge.insert(padNum);
   return true;
}

double AtPulse::GetGain(int padNum, int numElectrons)
{
   if (fMap->IsInhibited(padNum) == AtMap::InhibitType::kTotal)
      return 0;
   if (numElectrons <= 0)
      return 0;

   double lowGain = 1;
   if (fMap->IsInhibited(padNum) == AtMap::InhibitType::kLowGain)
      lowGain = fLowGainFactor;

   if (fUseFastGain && numElectrons > 10)
      return gRandom->Gaus(fGain, fAvgGainDeviation / TMath::Sqrt(numElectrons)) * lowGain;

   double g = 0;
   for (Int_t i = 0; i < numElectrons; i++)
      g += fGainFunc->GetRandom();
   return g / numElectrons * lowGain;
}
