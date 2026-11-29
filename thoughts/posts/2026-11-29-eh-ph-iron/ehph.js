// Eh-pH (Pourbaix) diagram and speciation for the Fe-S-C-O-H system at 25 °C.
// log K values follow PHREEQC's phreeqc.dat (Parkhurst & Appelo, 2013).
(function (root) {
  const LN10 = Math.LN10, NERNST = 0.05916; // V per pe unit at 25 °C

  // Aqueous Fe species: log activity relative to Fe2+ (ox=2) or Fe3+ (ox=3).
  // terms: k + a*pH + s*logSO4 + c*logCO3 ; z = charge
  const SPECIES = [
    { id: 'Fe2+', ox: 2, z: 2, k: 0, a: 0 },
    { id: 'FeOH+', ox: 2, z: 1, k: -9.5, a: 1 },
    { id: 'Fe(OH)2(aq)', ox: 2, z: 0, k: -20.57, a: 2 },
    { id: 'Fe(OH)3-', ox: 2, z: -1, k: -31.0, a: 3 },
    { id: 'FeSO4(aq)', ox: 2, z: 0, k: 2.25, s: 1 },
    { id: 'FeHSO4+', ox: 2, z: 1, k: 1.08 + 1.988, a: -1, s: 1 },
    { id: 'FeHCO3+', ox: 2, z: 1, k: 2.0 + 10.329, a: -1, c: 1 },
    { id: 'FeCO3(aq)', ox: 2, z: 0, k: 4.38, c: 1 },
    { id: 'Fe3+', ox: 3, z: 3, k: 0, a: 0 },
    { id: 'FeOH2+', ox: 3, z: 2, k: -2.19, a: 1 },
    { id: 'Fe(OH)2+', ox: 3, z: 1, k: -5.67, a: 2 },
    { id: 'Fe(OH)3(aq)', ox: 3, z: 0, k: -12.56, a: 3 },
    { id: 'Fe(OH)4-', ox: 3, z: -1, k: -21.6, a: 4 },
    { id: 'FeSO4+', ox: 3, z: 1, k: 3.92, s: 1 },
    { id: 'Fe(SO4)2-', ox: 3, z: -1, k: 5.38, s: 2 },
    { id: 'FeHSO4 2+', ox: 3, z: 2, k: 2.48 + 1.988, a: -1, s: 1 }
  ];
  const LOGK_FE23 = -13.02; // Fe2+ = Fe3+ + e-
  // Solids: function returning log a(Fe2+) in equilibrium with the solid.
  const SOLIDS = {
    'Ferrihydrite': (pH, pe) => 4.891 - 3 * pH - pe - LOGK_FE23,
    'Goethite': (pH, pe) => -1.0 - 3 * pH - pe - LOGK_FE23,
    'Fe(OH)2(s)': (pH) => 12.85 - 2 * pH,
    'Siderite': (pH, pe, L) => -10.89 - L.lCO3,
    'Pyrite': (pH, pe, L) => -18.479 - 2 * L.lHS - 2 * pH - 2 * pe,
    'FeS(ppt)': (pH, pe, L) => -3.915 - pH - L.lHS
  };

  function gammaFn(I) {
    if (!(I > 0)) return () => 1;
    const sI = Math.sqrt(I), f = sI / (1 + sI) - 0.3 * I;
    const cache = {};
    return z => (cache[z] !== undefined ? cache[z] : (cache[z] = Math.pow(10, -0.509 * z * z * f)));
  }
  // log10(sum 10^x) stable
  function lse(arr) { let m = -Infinity; for (const v of arr) if (v > m) m = v; if (m === -Infinity) return m; let s = 0; for (const v of arr) s += Math.pow(10, v - m); return m + Math.log10(s); }

  // Ligand activities given totals (mol/L) of free S and C.
  function ligands(pH, pe, ST, CT, g) {
    const lg1 = Math.log10(g(1)), lg2 = Math.log10(g(2));
    // sulfur: relative to SO4-2 activity; concentration terms
    const lHSrel = 33.65 - 9 * pH - 8 * pe;
    const sTerms = [-lg2, 1.988 - pH - lg1, lHSrel - lg1, lHSrel + 6.994 - pH];
    const lSO4 = ST > 0 ? Math.log10(ST) - lse(sTerms) : -30;
    const cTerms = [-lg2, 10.329 - pH - lg1, 16.681 - 2 * pH];
    const lCO3 = CT > 0 ? Math.log10(CT) - lse(cTerms) : -30;
    return { lSO4, lCO3, lHS: lSO4 + lHSrel, lHSO4: lSO4 + 1.988 - pH, lHCO3: lCO3 + 10.329 - pH,
      sFrac: { 'SO4 2-': sTerms[0], 'HSO4-': sTerms[1], 'HS-': sTerms[2], 'H2S(aq)': sTerms[3] }, lse: lse(sTerms) };
  }

  // log activity of each species relative to Fe2+ activity
  function relLog(sp, pH, pe, L) {
    let v = sp.k + (sp.a || 0) * pH + (sp.s || 0) * L.lSO4 + (sp.c || 0) * L.lCO3;
    if (sp.ox === 3) v += pe + LOGK_FE23;
    return v;
  }

  // Full speciation of dissolved Fe. Returns log concentrations and fractions.
  function speciate(pH, pe, FeT, ST, CT, I) {
    const g = gammaFn(I);
    let Sfree = ST, Cfree = CT, L, logs, lFe2;
    for (let it = 0; it < 4; it++) {
      L = ligands(pH, pe, Sfree, Cfree, g);
      logs = SPECIES.map(sp => relLog(sp, pH, pe, L) - Math.log10(g(sp.z)));
      lFe2 = Math.log10(FeT) - lse(logs); // log activity of Fe2+
      // ligand bound to Fe
      let boundS = 0, boundC = 0;
      SPECIES.forEach((sp, i) => { const c = Math.pow(10, lFe2 + logs[i]); if (sp.s) boundS += sp.s * c; if (sp.c) boundC += sp.c * c; });
      Sfree = Math.max(ST - boundS, ST * 1e-3); Cfree = Math.max(CT - boundC, CT * 1e-3);
    }
    const conc = logs.map(v => Math.pow(10, lFe2 + v));
    const tot = conc.reduce((a, b) => a + b, 0);
    return { lFe2, L, g, conc, frac: conc.map(c => c / tot), tot };
  }

  // log a(Fe2+) in equilibrium with solid; and dissolved FeT at that point
  function solidEq(name, pH, pe, L) { return SOLIDS[name](pH, pe, L); }
  function sumRel(pH, pe, L, g) { return lse(SPECIES.map(sp => relLog(sp, pH, pe, L) - Math.log10(g(sp.z)))); }

  // Predominance at one point
  function predominant(pH, pe, FeT, ST, CT, g, solids) {
    const L = ligands(pH, pe, ST, CT, g);
    const lsum = sumRel(pH, pe, L, g);
    let best = null, bestFe = Math.log10(FeT);
    for (const s of solids) {
      if ((s === 'Pyrite' || s === 'FeS(ppt)') && !(ST > 0)) continue;
      if (s === 'Siderite' && !(CT > 0)) continue;
      const lFeEq = solidEq(s, pH, pe, L) + lsum; // log total dissolved Fe in eq. with solid
      if (lFeEq < bestFe) { bestFe = lFeEq; best = s; }
    }
    if (best) return best;
    let bi = 0, bv = -Infinity;
    SPECIES.forEach((sp, i) => { const v = relLog(sp, pH, pe, L) - Math.log10(g(sp.z)); if (v > bv) { bv = v; bi = i; } });
    return SPECIES[bi].id;
  }

  // Unit helpers
  const MW = { Fe: 55.845, SO4: 96.06, HCO3: 61.017, CaCO3: 100.087 };
  function totalsFromSample(s) {
    const FeT = Math.max(s.fe, 1e-6) / MW.Fe / 1000;
    const ST = Math.max(s.so4, 0) / MW.SO4 / 1000;
    const pH = s.pH;
    // carbonate: alpha fractions at sample pH (ideal)
    const h = Math.pow(10, -pH), k1 = Math.pow(10, -6.352), k2 = Math.pow(10, -10.329);
    const D = h * h + h * k1 + k1 * k2, a1 = h * k1 / D, a2 = k1 * k2 / D;
    let CT;
    if (s.alkUnit === 'HCO3') CT = (Math.max(s.alk, 0) / MW.HCO3 / 1000) / Math.max(a1, 1e-12);
    else { const eq = Math.max(s.alk, 0) / (MW.CaCO3 / 2) / 1000; CT = eq / Math.max(a1 + 2 * a2, 1e-12); }
    CT = Math.max(CT, 1e-5); // at least ~ atmospheric equilibrium
    // ionic strength estimate: sulfate with mixed mono/divalent cations, bicarbonate with Ca
    const I = Math.min(0.5, 3.5 * ST + 1.5 * CT * a1 + 1e-4);
    return { FeT, ST, CT, I };
  }
  const PROBES = { 'SHE (already Eh)': 0, 'Ag/AgCl, 3 M KCl': 210, 'Ag/AgCl, 4 M KCl': 200, 'Ag/AgCl, saturated KCl': 197, 'Calomel (SCE), saturated KCl': 241 };
  function ehOf(s) { // returns Eh in V
    if (s.redoxType === 'pe') return s.redox * NERNST;
    if (s.redoxType === 'Eh') return s.redox / 1000;
    const off = s.probe === 'Custom offset' ? s.offset : (PROBES[s.probe] || 0);
    return (s.redox + off) / 1000;
  }

  root.EHPH = { SPECIES, SOLIDS, NERNST, PROBES, speciate, predominant, ligands, sumRel, solidEq, gammaFn, totalsFromSample, ehOf, lse };
})(typeof window !== 'undefined' ? window : globalThis);
