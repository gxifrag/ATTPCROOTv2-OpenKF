/// @file res_incl_cut_C16.C
/// @brief Inclusive Ex resolution per generated state with the SAME cuts as a data fit, from the per-event trees "ev"
///        written by res_ex_C16.C (writeTree = kTRUE) for the resolution grid, (p,d) or (d,t). 27 Nov 2026.
///
/// The cuts are on the FITTED ejectile KE and the reconstructed theta_cm, as in the data fits:
///   (p,d) Personalized_KE15 (fit_pd_personalized.C): KE 2-15 with keOff -0.1 -> fitted KE < 15.1, theta_cm 15-55
///   (p,d) Jie_KEall_kc_cat_20261126 (fit_pd_definitive.C): KE 2-30 -> < 30.1, theta_cm 15-80 (the data also apply an
///         angle correction kc, which has no counterpart in the simulation)
///   (d,t) CDT_cap040_free_KE2-15 (fit_dt_definitive.C): KE 2-15 (keOff 0), theta_cm < 45
/// res_ex_C16.C already applies the other analysis cuts (chi2, vz, (p,d) KE 2-30, (d,t) lab theta > 15).
/// Same core estimator as res_ex_C16.C / res_tcm_slices_C16.C (iterated gaussian, +-2 sigma around the peak).
///
///   root -l -b -q 'res_incl_cut_C16.C("/media/georgina/Aurio/Georgina/resolution_C16/fit/res_tcm")'
///   root -l -b -q 'res_incl_cut_C16.C("<dir>","pd",2,30.1,15,80,"_KE30_tcm15-80")'
///   root -l -b -q 'res_incl_cut_C16.C("<dir>","dt",2,15,0,45,"_KE2-15_tcm0-45")'
/// Writes <dir>/summary_incl_<reac><tag>.txt ((p,d) default tag keeps its first name, summary_incl_KE15_tcm15-55.txt)
/// with one RESULT line per (config, state), in the format of fit/summary.txt.
void res_incl_cut_C16(TString dir = "/media/georgina/Aurio/Georgina/resolution_C16/fit/res_tcm", TString reac = "pd",
                      double keLo = -1, double keHi = 15.1, double tcmLo = 15.0, double tcmHi = 55.0,
                      TString tag = "_KE15_tcm15-55")
{
   const bool pd = (reac == "pd");
   std::vector<TString> tags;
   std::vector<double> exs;
   std::vector<const char *> cfgs;
   if (pd) {
      tags = {"gs_s5001", "ex1_s5002", "g1_s5003", "g2_s5004", "ex2_s5005", "ex3_s5006", "g6_s5007", "g7_s5008"};
      exs = {0.0, 0.740, 1.0, 2.0, 3.103, 4.657, 6.0, 7.0};
      cfgs = {"std", "prod", "gfTab", "gfCB", "gfC"};
   } else {
      tags = {"gs_s6001", "ex1_s6002", "g1_s6003", "g2_s6004", "ex2_s6005", "ex3_s6006", "g6_s6007", "ex4_s6008", "g7_s6009",
              "g8_s6010"};
      exs = {0.0, 0.740, 1.0, 2.0, 3.103, 4.657, 6.0, 6.358, 7.0, 8.0};
      cfgs = {"alt", "prod", "gfTab", "gfCB", "gfC"};
   }

   auto core = [](TH1D *h, double &mu, double &sg, double &emu, double &esg) {
      mu = sg = emu = esg = -1;
      if (h->GetEntries() < 30) return;
      int bm = h->GetMaximumBin();
      double half = 0.5 * h->GetBinContent(bm);
      int bl = bm, br = bm;
      while (bl > 1 && h->GetBinContent(bl) > half) --bl;
      while (br < h->GetNbinsX() && h->GetBinContent(br) > half) ++br;
      double c = h->GetBinCenter(bm), w = std::max((h->GetBinCenter(br) - h->GetBinCenter(bl)) / 2.3548, 0.05);
      TF1 g("g", "gaus", c - 2 * w, c + 2 * w);
      for (int it = 0; it < 4; ++it) {
         g.SetRange(c - 2 * w, c + 2 * w);
         h->Fit(&g, "QNR");
         c = g.GetParameter(1);
         w = std::max(std::fabs(g.GetParameter(2)), 0.02);
      }
      mu = c; sg = w; emu = g.GetParError(1); esg = g.GetParError(2);
   };

   TString outName = (pd && tag == "_KE15_tcm15-55") ? Form("%s/summary_incl%s.txt", dir.Data(), tag.Data())
                                                     : Form("%s/summary_incl_%s%s.txt", dir.Data(), reac.Data(), tag.Data());
   FILE *fo = fopen(outName.Data(), "w");
   fprintf(fo, "# inclusive core sigma, %s grid, fitted KE %.1f-%.1f MeV, theta_cm %.0f-%.0f deg (res_incl_cut_C16.C)\n",
           reac.Data(), keLo, keHi, tcmLo, tcmHi);
   for (auto c : cfgs) {
      for (size_t i = 0; i < tags.size(); ++i) {
         TString fn = Form("%s/%s_%s_%s.root", dir.Data(), reac.Data(), tags[i].Data(), c);
         TFile f(fn);
         auto t = f.IsZombie() ? nullptr : (TTree *)f.Get("ev");
         if (!t) { printf("missing %s\n", fn.Data()); continue; }
         float ex, tcm, ke;
         t->SetBranchAddress("ex", &ex);
         t->SetBranchAddress("tcm", &tcm);
         t->SetBranchAddress("ke", &ke);
         TH1D h("h", "", 320, -2, 2);
         h.SetDirectory(nullptr);
         for (Long64_t k = 0; k < t->GetEntries(); ++k) {
            t->GetEntry(k);
            if (!std::isfinite(tcm) || !std::isfinite(ex)) continue;
            if (ke < keLo || ke >= keHi || tcm < tcmLo || tcm >= tcmHi) continue;
            h.Fill(ex - exs[i]);
         }
         double mu, sg, emu, esg;
         core(&h, mu, sg, emu, esg);
         const char *line = Form("RESULT %s %s Ex %.3f  sel %.0f  bias %.4f +- %.4f  sigma %.4f +- %.4f", c, reac.Data(),
                                 exs[i], h.GetEntries(), mu, emu, sg, esg);
         printf("%s\n", line);
         fprintf(fo, "%s\n", line);
      }
   }
   fclose(fo);
   printf("wrote %s\n", outName.Data());
}
