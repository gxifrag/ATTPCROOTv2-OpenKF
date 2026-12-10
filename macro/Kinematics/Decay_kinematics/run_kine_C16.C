/// Kinematic lines for 16C(p,d)15C and 16C(d,t)15C at the beam energy of a given vertex z.
///
/// The beam energy at z is computed with CATIMA from E0 at the entrance (z = 0), in the gas of each
/// reaction (same convention as res_ex_C16.C): H2 3.308e-5 g/cm3 for (p,d), D2 6.61e-5 g/cm3 for (d,t).
/// Then Mainrel.cxx is called once per reaction and 15C state. Output: one text file per line,
///   <outDir>/C16_<pd|dt>_<state>_z<z>.txt   columns: thetaCM  theta_light  E_light  theta_15C  E_15C
/// (z with a decimal point is written with "p": z = 312.5 -> _z312p5).
///
/// Run from this directory (Mainrel reads masstable.dat from the working directory):
///   root -l -b -q 'run_kine_C16.C(250., 184.0)'
///   root -l -b -q 'run_kine_C16.C(312.5, 184.0, ".", "dt")'   // only (d,t): middle of its 25-600 mm window
void run_kine_C16(double zMM = 250., double E0 = 184.0, TString outDir = ".", TString only = "")
{
   TString zTag = Form("%g", zMM);
   zTag.ReplaceAll(".", "p");
   gSystem->Load("libAtTools.so");
   gROOT->ProcessLine(".L Mainrel.cxx");

   struct Reac {
      const char *name;
      int A2, Z2, A4, Z4; // target, light ejectile
      int gasA;           // gas atom A (CATIMA material)
      double rho;         // g/cm3
   };
   const std::vector<Reac> reacs = {{"pd", 1, 1, 2, 1, 1, 3.308e-5}, {"dt", 2, 1, 3, 1, 2, 6.61e-5}};
   const std::vector<std::pair<TString, double>> states = {
      {"gs", 0.0}, {"0.740", 0.740}, {"3.103", 3.103}, {"4.658", 4.658}};

   for (const auto &r : reacs) {
      if (only != "" && only != r.name)
         continue;
      AtTools::AtELossCATIMA cat(r.rho);
      cat.SetProjectile(16, 6, 16.0147);
      cat.SetMaterial({std::make_tuple(r.gasA, 1, 1)});
      const double Ez = zMM > 0 ? cat.GetEnergy(E0, zMM) : E0;
      printf("\n=== %s: E0 %.3f MeV at z=0 -> %.3f MeV at z=%g mm (dE %.3f)\n", r.name, E0, Ez, zMM, E0 - Ez);
      auto st = states;
      if (TString(r.name) == "dt")
         st.push_back({"6.727", 6.727}); // feature seen in the (d,t) data, drawn by plot_dt_kinematics.C
      for (const auto &[label, ex] : st) {
         TString out = Form("%s/C16_%s_%s_z%s.txt", outDir.Data(), r.name, label.Data(), zTag.Data());
         gROOT->ProcessLine(
            Form("Mainrel(%d,%d,%d,%d,%f,%f,\"%s\")", r.A2, r.Z2, r.A4, r.Z4, ex, Ez, out.Data()));
      }
   }
}
