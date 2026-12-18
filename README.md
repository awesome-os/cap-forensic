# `awesome-os/cap-forensic`

Awesome-OS Native Capability (`io.github.awesome-os.cap-forensic`) wrapping the cleaned C++17 `libcrimlab` forensic and sociolegal statistics core (`GPL-3.0-or-later`) with post-quantum evidence capsule sealing via `io.github.awesome-os.cap-noqtis` (`ML-DSA-65`).

## Cleaned C++17 Core

Upstream R, Python, packaging, and documentation scaffolding has been stripped while preserving the standalone C++17 C-ABI core:

- `CMakeLists.txt` & `DESCRIPTION` (version source for CMake)
- `src/` (`src/crimlab.h` C ABI + C++17 statistical kernels)
- `cli/` (`jrun.cpp`, `web.cpp`, `main.cpp`, `*.inc`, `*.h` required by `CMakeLists.txt`)
- `cmake/`, `COPYING`, `LICENSES/`, `NOTICE`, `SECURITY.md`

### Forensic Domain Families

- `evidence-lr` — Likelihood ratios, $C_{\text{llr}}$, Tippett plots, empirical cross-entropy
- `dna-genotypes` — Balding–Nichols match probabilities, mixture LRs, kinship & paternity indices
- `toxicology-eyewitness` — Widmark BAC (Seidl–Jensen–Alt), alcohol/drug screens, eyewitness ROC/CAC
- `disparities-benchmarks` — Veil-of-darkness, outcome tests, benchmark decomposition, risk-score audits
- `spatial-crime` — Hotspot scans, near-repeat analysis, kriging, WKT export, empirical Bayes road safety
- `oversight-reports` — Causal policy evaluation (DiD, event studies, synthetic control, RDD) & small-count bounds

## Post-Quantum Evidence Capsule Sealing (`cap-noqtis`)

`manifest.json` declares `"requires": ["io.github.awesome-os.cap-noqtis"]`. `sealForensicCapsule()` and `verifyForensicCapsule()` (exposed through `forensic.sealCapsule` and `forensic.verifyCapsule`) delegate directory-level evidence sealing and verification to `awesome-os/cap-noqtis` using `ML-DSA-65` by default (or an injected `NoqtisSealer`).

## Commands

```bash
# Run unit tests (zero npm dependencies, Node.js native TypeScript)
npm test

# Build native ELF64 libcrimlab.so with Clang++ + LLD + ccache
npm run build:native

# Compute SemVer-Triplet, sync manifest.json/package.json, and pack OCI-CAS prebuilt
npm run build:prebuilt
```

## License

`GPL-3.0-or-later` — see [COPYING](./COPYING), [NOTICE](./NOTICE), and [LICENSES/](./LICENSES/).
