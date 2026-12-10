/// @file hit_stats_pd.C
/// @brief Per-track hit statistics of a reconstructed file (data or simulation), for matching the
///        (p,d) simulation gain to the a1975 H2 data.
///
/// Gain sets how many electrons reach a pad, hence which pads cross the PSA threshold, hence how
/// many hits a track keeps and how much charge each hit carries. Compared here, per track:
///   - hits per track            (what Yassid's (d,t) scan matched, 16C_dt/run_reco_batch_dt.sh)
///   - hits per mm of track      (less dependent on which species dominate the sample)
///   - charge per hit            (the most direct gain observable)
/// Tracks with fewer than minHits hits (noise) or more than maxHits (beam) are skipped, the same
/// cut as the (d,t) scan (>500 removed).
///
/// Data and simulation must go through the SAME chain (PSA, threshold, track finder) or the
/// comparison measures the chain, not the gain. The a1975 run-0106 reference
/// (psa_cmp_2026-11-20/multifit/run_0106_reco.root) is AtPSAMultiFit thr 20, tau 0.72 us,
/// 4 peaks, min sep 4, prominence off, TC 15 / 7.5 -- the defaults of run_reco_a1975_sim.C.
///
///   root -l -b -q 'hit_stats_pd.C("reco.root", 2000, "AtPatternEvent")'
/// Prints one line beginning with HITSTATS for scripts to grep.

double median(std::vector<double> v)
{
   if (v.empty())
      return -1;
   std::sort(v.begin(), v.end());
   size_t n = v.size();
   return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

void hit_stats_pd(TString file, Long64_t nEv = 2000, TString branch = "AtPatternEvent", int minHits = 5,
                  int maxHits = 500, TString label = "")
{
   TFile f(file);
   auto t = (TTree *)f.Get("cbmsim");
   if (!t) {
      std::cout << "no cbmsim in " << file << std::endl;
      return;
   }
   TTreeReader r(t);
   TTreeReaderValue<TClonesArray> arr(r, branch);
   std::vector<double> hpt, hpmm, qph;
   Long64_t nRead = 0, nTr = 0, nBeam = 0, nNoise = 0;
   while (r.Next() && (nEv <= 0 || nRead < nEv)) {
      ++nRead;
      auto pat = arr->GetEntriesFast() ? dynamic_cast<AtPatternEvent *>(arr->At(0)) : nullptr;
      if (!pat)
         continue;
      for (auto &tr : pat->GetTrackCand()) {
         auto &hits = tr.GetHitArray();
         int n = hits.size();
         if (n > maxHits) {
            ++nBeam;
            continue;
         }
         if (n < minHits) {
            ++nNoise;
            continue;
         }
         ++nTr;
         hpt.push_back(n);
         double lmax = 0;
         for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
               lmax = std::max(lmax, std::sqrt((hits[i]->GetPosition() - hits[j]->GetPosition()).Mag2()));
         if (lmax > 10) // mm; shorter tracks give an unstable ratio
            hpmm.push_back(n / lmax);
         for (auto &h : hits)
            qph.push_back(h->GetCharge());
      }
   }
   printf("HITSTATS %-14s events %6lld tracks %6lld (beam %lld, noise %lld)  hits/track %6.1f  hits/mm %6.3f  "
          "charge/hit %8.1f\n",
          label.Length() ? label.Data() : gSystem->BaseName(file), nRead, nTr, nBeam, nNoise, median(hpt),
          median(hpmm), median(qph));
}
