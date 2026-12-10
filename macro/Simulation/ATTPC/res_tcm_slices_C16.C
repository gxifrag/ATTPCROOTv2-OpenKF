/// @file res_tcm_slices_C16.C
/// @brief Ex resolution per generated state AND per theta_cm slice, from the per-event trees "ev" written by
///        res_ex_C16.C (writeTree = kTRUE) for the resolution grid (run_res_tcm_C16.sh). 27 Nov 2026 (Jie Q2).
///
/// For each (reaction, config, generated Ex) and each slice of the RECONSTRUCTED theta_cm (as the data are sliced),
/// fits the core of Ex_rec - Ex_gen with the same iterated gaussian as res_ex_C16.C (+-2 sigma around the peak).
/// Also gives sigma(Ex) / sigma(0.740) per slice: the data fits use the 0.740 width of each slice as the resolution
/// of every state, so this ratio is what the simulation says about that assumption.
///
///   root -l -b -q 'res_tcm_slices_C16.C("/media/georgina/Aurio/Georgina/resolution_C16/fit/res_tcm")'
/// Writes <dir>/res_tcm_slices.txt (one SLICE line per point and slice) and <dir>/res_tcm_slices.root (graphs).
// tcm0: lower edge of the first slice (15 = the data slices 15-25, 25-35, ...); keHi: upper cut on the fitted ejectile KE
// (the data cut KE + keOff < 15 with keOff -0.1 is KE < 15.1; the simulation has no keOff); tag: suffix of the outputs.
void res_tcm_slices_C16(TString dir = "/media/georgina/Aurio/Georgina/resolution_C16/fit/res_tcm", double dcm = 10.0,
                        int minN = 60, double tcm0 = 0.0, double keHi = 1e9, TString tag = "")
{
   struct P { const char *r, *tag, *cfg; double ex; };
   std::vector<P> pts;
   const char *pdT[8] = {"gs_s5001", "ex1_s5002", "g1_s5003", "g2_s5004", "ex2_s5005", "ex3_s5006", "g6_s5007", "g7_s5008"};
   const double pdE[8] = {0.0, 0.740, 1.0, 2.0, 3.103, 4.657, 6.0, 7.0};
   const char *dtT[10] = {"gs_s6001", "ex1_s6002", "g1_s6003", "g2_s6004", "ex2_s6005", "ex3_s6006", "g6_s6007",
                          "ex4_s6008", "g7_s6009", "g8_s6010"};
   const double dtE[10] = {0.0, 0.740, 1.0, 2.0, 3.103, 4.657, 6.0, 6.358, 7.0, 8.0};
   // gfTab / gfCB / gfC: genfit with material effects + back-extrapolation, three dE/dx models (fit/run_gfmat_grid.sh)
   for (auto c : {"std", "prod", "gfTab", "gfCB", "gfC"})
      for (int i = 0; i < 8; ++i) pts.push_back({"pd", pdT[i], c, pdE[i]});
   for (auto c : {"alt", "prod"})
      for (int i = 0; i < 10; ++i) pts.push_back({"dt", dtT[i], c, dtE[i]});

   // same core estimator as res_ex_C16.C
   auto core = [](TH1D *h, double &mu, double &sg, double &esg) {
      mu = sg = esg = -1;
      if (h->GetEntries() < 30) return;
      int bm = h->GetMaximumBin();
      double half = 0.5 * h->GetBinContent(bm);
      int bl = bm, br = bm;
      while (bl > 1 && h->GetBinContent(bl) > half) --bl;
      while (br < h->GetNbinsX() && h->GetBinContent(br) > half) ++br;
      double c = h->GetBinCenter(bm), w = std::max((h->GetBinCenter(br) - h->GetBinCenter(bl)) / 2.3548, 0.03);
      TF1 g("g", "gaus", c - 2 * w, c + 2 * w);
      for (int it = 0; it < 4; ++it) {
         g.SetRange(c - 2 * w, c + 2 * w);
         h->Fit(&g, "QNRL");
         c = g.GetParameter(1);
         w = std::max(std::fabs(g.GetParameter(2)), 0.015);
      }
      mu = c; sg = w; esg = g.GetParError(2);
   };

   FILE *fo = fopen(Form("%s/res_tcm_slices%s.txt", dir.Data(), tag.Data()), "w");
   fprintf(fo, "# slices of %.0f deg from %.0f deg, fitted KE < %g MeV\n", dcm, tcm0, keHi);
   fprintf(fo, "# reac cfg Ex_gen tcm_lo tcm_hi N sigma[MeV] err bias[MeV]   (core gaussian of Ex_rec - Ex_gen)\n");
   TFile fr(Form("%s/res_tcm_slices%s.root", dir.Data(), tag.Data()), "RECREATE");
   const int NS = (int)std::lround((90.0 - tcm0) / dcm);
   for (auto &p : pts) {
      TString fn = Form("%s/%s_%s_%s.root", dir.Data(), p.r, p.tag, p.cfg);
      TFile f(fn);
      auto t = f.IsZombie() ? nullptr : (TTree *)f.Get("ev");
      if (!t) { printf("missing %s\n", fn.Data()); continue; }
      float ex, tcm, ke;
      t->SetBranchAddress("ex", &ex);
      t->SetBranchAddress("tcm", &tcm);
      t->SetBranchAddress("ke", &ke);
      long nAll = 0, nKe = 0, nAll60 = 0, nKe60 = 0;
      std::vector<TH1D *> h(NS);
      for (int k = 0; k < NS; ++k) { h[k] = new TH1D(Form("h%d", k), "", 320, -2, 2); h[k]->SetDirectory(nullptr); }
      for (Long64_t i = 0; i < t->GetEntries(); ++i) {
         t->GetEntry(i);
         if (!std::isfinite(tcm) || !std::isfinite(ex)) continue;
         ++nAll; if (tcm > 60) ++nAll60;
         if (ke >= keHi) continue;
         ++nKe; if (tcm > 60) ++nKe60;
         int k = (int)std::floor((tcm - tcm0) / dcm);
         if (k >= 0 && k < NS) h[k]->Fill(ex - p.ex);
      }
      auto gr = new TGraphErrors();
      gr->SetName(Form("sig_%s_%s_%.3f", p.r, p.cfg, p.ex));
      for (int k = 0; k < NS; ++k) {
         if (h[k]->GetEntries() < minN) { delete h[k]; continue; }
         double mu, sg, esg;
         core(h[k], mu, sg, esg);
         if (sg > 0) {
            fprintf(fo, "SLICE %s %-4s %5.3f %4.0f %4.0f %6.0f %.4f %.4f %+.4f\n", p.r, p.cfg, p.ex, tcm0 + k * dcm, tcm0 + (k + 1) * dcm,
                    h[k]->GetEntries(), sg, esg, mu);
            gr->AddPoint(tcm0 + (k + 0.5) * dcm, sg);
            gr->SetPointError(gr->GetN() - 1, 0, esg);
         }
         delete h[k];
      }
      fprintf(fo, "COUNT %s %-4s %5.3f all %ld above60 %ld | KEcut %ld above60 %ld\n", p.r, p.cfg, p.ex, nAll, nAll60, nKe, nKe60);
      fr.cd();
      gr->Write();
   }
   fclose(fo);
   printf("wrote %s/res_tcm_slices%s.{txt,root}\n", dir.Data(), tag.Data());
}
