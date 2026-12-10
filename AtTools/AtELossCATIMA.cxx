#include "AtELossCATIMA.h"

#include <FairLogger.h>

#include <cmath>
namespace AtTools {

AtELossCATIMA::AtELossCATIMA(double density, std::vector<std::tuple<int, int, int>> materialComponents)
   : AtELossModel(density)
{
   SetMaterial(materialComponents);
}

double AtELossCATIMA::GetdEdx(double energy) const
{
   if (fProjectile == nullptr) {
      LOG(warning)
         << " Warning in AtTools::AtELossCATIMA::GetdEdx : The projectile was not set! GetdEdx will return 0!";
      return 0;
   }

   if (fProjectileMassAmu <= 0) {
      LOG(error) << " Error in AtTools::AtELossCATIMA::GetdEdx : The projectile's mass in umas can not be <= 0! "
                    "GetdEdx will return 0!";
      return 0;
   }

   // The UKF state can transiently take KE <= 0 or NaN when the particle is near rest during integration:
   // DedxMassic returns 0 then (no further energy loss).
   double dEdx = DedxMassic(energy) * fDensity; // MeV/cm
   return dEdx / 10.0;                          // convert to MeV/mm
}

double AtELossCATIMA::DedxMassic(double energy) const
{
   if (fProjectile == nullptr || fMaterial == nullptr || fProjectileMassAmu <= 0)
      return 0;
   if (!std::isfinite(energy) || energy <= 0)
      return 0;
   catima::Projectile p = *fProjectile;
   p.T = energy / fProjectileMassAmu;
   const double dedx = catima::dedx(p, *fMaterial, fConfig); // MeV/(g/cm^2), electronic + nuclear
   return std::isfinite(dedx) && dedx > 0 ? dedx : 0;
}

double AtELossCATIMA::GetRange(double energyIni, double energyFin) const
{
   if (energyFin < 0) {
      LOG(warning) << " Warning in AtTools::AtELossCATIMA::GetRange : The final energy was set to a negative value! "
                      "Setting energyFin to 0!";
      energyFin = 0;
   }

   if (energyFin == 0) {
      fProjectile->T = energyIni / fProjectileMassAmu;
      const double r = catima::range(*fProjectile, *fMaterial, fConfig) / fDensity * 10.;
      if (std::isfinite(r))
         return r;
      // catima::range uses the cached range spline, which can be corrupted (see DedxMassic): step instead.
   }

   double remainingEnergy{energyIni};
   double range{0};
   while (remainingEnergy > energyFin) {
      double dEdx = DedxMassic(remainingEnergy) * fDensity;
      if (dEdx <= 0)
         break;
      double DE = dEdx * fRangeStepSize / 10.;

      if (remainingEnergy - energyFin > DE) {
         range += fRangeStepSize;
         remainingEnergy -= DE;
      } else {
         range += (remainingEnergy - energyFin) / dEdx * 10.;
         remainingEnergy = energyFin;
         break;
      }
   }
   return range;
}

double AtELossCATIMA::GetEnergy(double energyIni, double distance) const
{
   double remainingEnergy{energyIni};
   double range{0};
   while (range < distance) {
      if (!(remainingEnergy > 0))
         return 0; // stopped within the distance (also catches a NaN input)
      double dEdx = DedxMassic(remainingEnergy) * fDensity;
      double DE{};

      if (range + fRangeStepSize < distance) {
         DE = dEdx * fRangeStepSize / 10.;
         range += fRangeStepSize;
         remainingEnergy -= DE;
      } else {
         DE = dEdx * (distance - range) / 10.;
         range = distance;
         remainingEnergy -= DE;
         break;
      }
   }

   return remainingEnergy > 0 ? remainingEnergy : 0;
}
double AtELossCATIMA::GetRangeVariance(double energy) const
{
   if (fProjectile == nullptr || fMaterial == nullptr) {
      LOG(error) << "Projectile or material not set. Range variance is 0.";
      return 0;
   }
   auto range_var =
      catima::range_variance(*fProjectile, energy / fProjectileMassAmu, *fMaterial, fConfig); // range var in (g/cm^2)^2
   LOG(debug) << "Range variance in (g/cm^2)^2: " << range_var << " for energy: " << energy / fProjectileMassAmu
              << " MeV/u";
   range_var /= fDensity * fDensity; // convert to (cm)^2
   LOG(debug) << "Range variance in (cm)^2: " << range_var << " for energy: " << energy / fProjectileMassAmu
              << " MeV/u";
   return range_var * 100; // convert to mm^2
}

double AtELossCATIMA::GetElossStraggling(double energyIni, double energyFin) const
{
   if (fProjectile == nullptr || fMaterial == nullptr) {
      LOG(error) << "Projectile or material not set.";
      return 0;
   }
   if (energyFin > energyIni) {
      LOG(error) << "Final energy must be less than initial energy!";
      return 0;
   }
   auto energy_strag = catima::energy_straggling_from_E(*fProjectile, energyIni / fProjectileMassAmu,
                                                        energyFin / fProjectileMassAmu, *fMaterial, fConfig);
   return energy_strag;
}
double AtELossCATIMA::GetdEdxStraggling(double energyIni, double energyFin) const
{
   if (fProjectile == nullptr || fMaterial == nullptr) {
      LOG(error) << "Projectile or material not set. dEdx straggling is 0.";
      return 0;
   }
   auto dedx_min = GetdEdx(energyIni);
   auto dedx_max = GetdEdx(energyFin);
   if (std::abs(dedx_min - dedx_max) / dedx_min > 0.01) {
      LOG(warning) << "From " << energyIni << " to " << energyFin
                   << " MeV the dEdx is not constant. dEdx straggling calculation is unreliable.";
   }
   auto dE_st = GetElossStraggling(energyIni, energyFin);
   auto factor = dE_st / (energyIni - energyFin);
   return factor * dedx_min;
}
double AtELossCATIMA::GetdEdxStragglingCATIMA(double energy, double intDistance) const
{
   if (fProjectile == nullptr || fMaterial == nullptr) {
      LOG(error) << "Projectile or material not set. dEdx straggling is 0.";
      return 0;
   }
   double dEdxi = DedxMassic(energy); // MeV/(g/cm^2)
   if (dEdxi <= 0)
      return 0;

   intDistance *= 10 * fDensity; // Convert to g/cm^2.

   auto oldT = fProjectile->T;
   fProjectile->T = energy / fProjectileMassAmu;                     // Set the projectile's
   auto dE_st = catima::domega2dx(*fProjectile, *fMaterial) / dEdxi; // domega in MeV/(g/cm^2)
   fProjectile->T = oldT;                                            // Restore the projectile's T

   dE_st /= intDistance;         // Get the variance in stopping power (MeV/(g/cm^2))
   dE_st *= fDensity * fDensity; // Convert to MeV^2/cm^2
   dE_st *= 100;                 // Convert to MeV^2/mm^2
   return std::sqrt(dE_st);      // Returns the factor for dEdx straggling
}

std::vector<std::pair<double, double>>
AtELossCATIMA::GetBraggCurve(double energy, double rangeStepSize, double totalFractionELoss) const
{
   if (rangeStepSize == 0)
      return GetBraggCurve(energy, fRangeStepSize, totalFractionELoss);

   std::vector<std::pair<double, double>> braggCurve;

   double remainingEnergy{energy};
   double range{};
   while (remainingEnergy / energy > totalFractionELoss) {

      double dEdx = DedxMassic(remainingEnergy) * fDensity;     // MeV/cm
      if (dEdx <= 0)
         break;
      braggCurve.push_back(std::make_pair(dEdx / 10.0, range)); // store in MeV/mm

      double DE = dEdx * rangeStepSize / 10.;
      if (DE > remainingEnergy)
         break;

      remainingEnergy -= DE;
      range += rangeStepSize;
   }

   return braggCurve;
}

void AtELossCATIMA::SetMaterial(std::vector<std::tuple<int, int, int>> materialComponents)
{
   fMaterial = std::make_unique<catima::Material>();
   for (const auto &materialComponent : materialComponents) {
      fMaterial->add_element(std::get<0>(materialComponent), std::get<1>(materialComponent),
                             std::get<2>(materialComponent));
   }
   WarmUp();
}

void AtELossCATIMA::WarmUp()
{
   // catima caches stopping-power tables on the first calculate() for a
   // given (projectile, material) pair. If that first call happens later
   // in a heavyweight context (FairRunAna initialised, plugins loaded),
   // the cache initialisation can produce NaN tables — every subsequent
   // calculate() then returns NaN for any input. Forcing an early call
   // here on a known-good T=10 MeV/u primes the cache deterministically.
   // (2026-12: this did not prevent it. dE/dx, energy loss and Bragg curves now use DedxMassic, which does not
   // touch the cache; only catima::range and the straggling/variance functions still read it.)
   if (fProjectile != nullptr && fMaterial != nullptr && fProjectileMassAmu > 0)
      (void)catima::calculate(*fProjectile, *fMaterial, 10.0);
}

} // namespace AtTools