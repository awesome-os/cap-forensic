/**
 * @file cap/index.mts
 * @description Clean zero-dependency TypeScript capability API for
 * `io.github.awesome-os.cap-forensic` — C++17 Forensic & Sociolegal Statistics
 * (`libcrimlab`) with Post-Quantum Evidence Capsule Sealing via
 * `io.github.awesome-os.cap-noqtis` (ML-DSA-65).
 */
import { existsSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

export type ForensicFamilyId =
  | 'evidence-lr'
  | 'dna-genotypes'
  | 'toxicology-eyewitness'
  | 'disparities-benchmarks'
  | 'spatial-crime'
  | 'oversight-reports';

export interface ForensicFamilySpec {
  id: ForensicFamilyId;
  title: string;
  description: string;
  methods: readonly string[];
}

export interface CmakeConfigureOptions {
  sourceDir?: string;
  buildDir?: string;
  buildType?: 'Release' | 'RelWithDebInfo' | 'Debug';
  compiler?: string;
  useLld?: boolean;
  useCcache?: boolean;
}

export interface NoqtisSealResult {
  ok: boolean;
  status: number;
  stdout: string;
  stderr: string;
  binary: string;
}

export interface NoqtisSealer {
  'noqtis.seal': (keyFile: string, targetDir: string, binaryPath?: string) => NoqtisSealResult;
  'noqtis.check': (pubKeyFile: string, targetDir: string, binaryPath?: string) => NoqtisSealResult;
}

export type ForensicSealAlgorithm = 'ML-DSA-65' | 'ML-DSA-87' | 'SLH-DSA';

export interface ForensicCapsuleSealOptions {
  sealer?: NoqtisSealer;
  binaryPath?: string;
  algorithm?: ForensicSealAlgorithm;
}

export interface ForensicCapsuleSealResult extends NoqtisSealResult {
  provider: 'io.github.awesome-os.cap-noqtis';
  algorithm: ForensicSealAlgorithm;
  operation: 'seal' | 'verify';
  targetDir: string;
}

export const FORENSIC_FAMILIES: readonly ForensicFamilySpec[] = [
  {
    id: 'evidence-lr',
    title: 'Evidence & Likelihood Ratios',
    description:
      'Calibrated forensic likelihood ratios, log-likelihood-ratio cost (Cllr), Tippett curves, and empirical cross-entropy (ECE) diagnostics.',
    methods: [
      'log-likelihood-ratio-cost (Brummer & du Preez)',
      'calibrated-min-cllr',
      'tippett-plots',
      'empirical-cross-entropy',
      'database-search-corrections',
    ],
  },
  {
    id: 'dna-genotypes',
    title: 'DNA & Genotypes',
    description:
      'Genotype match probabilities with Balding-Nichols coancestry correction, DNA mixture likelihood ratios, kinship, and paternity indices.',
    methods: [
      'balding-nichols-match-probability',
      'mixture-likelihood-ratio',
      'kinship-index',
      'paternity-index',
      'allele-frequency-bounds',
    ],
  },
  {
    id: 'toxicology-eyewitness',
    title: 'Toxicology & Eyewitness',
    description:
      'Widmark blood alcohol concentration estimation with Seidl-Jensen-Alt factors, alcohol/drug screening scores, and eyewitness lineup ROC/CAC analysis.',
    methods: [
      'widmark-bac-seidl',
      'alcohol-drug-screening',
      'eyewitness-roc-auc',
      'confidence-accuracy-characteristic',
    ],
  },
  {
    id: 'disparities-benchmarks',
    title: 'Disparities & Benchmarks',
    description:
      'Veil-of-darkness contrasts (Grogger & Ridgeway), outcome tests and infra-marginality diagnostics, resident benchmark decompositions, and risk-score audits.',
    methods: [
      'veil-of-darkness',
      'outcome-test-inframarginality',
      'benchmark-decomposition',
      'dyadic-offending-rates',
      'risk-score-fairness-audit',
    ],
  },
  {
    id: 'spatial-crime',
    title: 'Spatial Crime Analysis',
    description:
      'Incident spatial statistics, near-repeat and hotspot scanning, kriging, WKT coordinate encoding, and road-safety empirical Bayes network screening.',
    methods: [
      'hotspot-scan',
      'near-repeat-analysis',
      'spatial-kriging',
      'wkt-geometry-export',
      'empirical-bayes-network-screening',
    ],
  },
  {
    id: 'oversight-reports',
    title: 'Oversight Reports & Policy Evaluation',
    description:
      'Causal policy evaluation (DiD, event studies, staggered adoption, synthetic control, RDD), small-count intervals, and machine-verified statistical bounds.',
    methods: [
      'difference-in-differences',
      'staggered-event-study',
      'synthetic-control',
      'regression-discontinuity',
      'small-count-intervals',
    ],
  },
];

export function getCmakeConfigureArgs(options: CmakeConfigureOptions = {}): string[] {
  const sourceDir = options.sourceDir ?? '.';
  const buildDir = options.buildDir ?? 'build/release';
  const buildType = options.buildType ?? 'Release';
  const compiler = options.compiler ?? 'clang++';

  const args = [
    '-S',
    sourceDir,
    '-B',
    buildDir,
    `-DCMAKE_BUILD_TYPE=${buildType}`,
    `-DCMAKE_CXX_COMPILER=${compiler}`,
  ];
  if (options.useLld) {
    args.push('-DCMAKE_EXE_LINKER_FLAGS=-fuse-ld=lld', '-DCMAKE_SHARED_LINKER_FLAGS=-fuse-ld=lld');
  }
  if (options.useCcache) {
    args.push('-DCMAKE_CXX_COMPILER_LAUNCHER=ccache');
  }
  return args;
}

const CAP_ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');

export async function resolveNoqtisSealer(): Promise<NoqtisSealer | null> {
  const candidates = [
    process.env.AWESOME_CAP_NOQTIS_DIR,
    join(CAP_ROOT, '..', 'cap-noqtis'),
  ].filter((p): p is string => Boolean(p));

  for (const dir of candidates) {
    const capFile = resolve(dir, 'cap', 'capability.mts');
    if (existsSync(capFile)) {
      const mod = (await import(pathToFileURL(capFile).href)) as {
        createNoqtisCapability?: () => NoqtisSealer;
      };
      if (typeof mod.createNoqtisCapability === 'function') {
        return mod.createNoqtisCapability();
      }
    }
  }
  return null;
}

export async function sealForensicCapsule(
  keyFile: string,
  targetDir: string,
  options: ForensicCapsuleSealOptions = {},
): Promise<ForensicCapsuleSealResult> {
  const algorithm: ForensicSealAlgorithm = options.algorithm ?? 'ML-DSA-65';
  const sealer = options.sealer ?? (await resolveNoqtisSealer());
  if (!sealer) {
    return {
      ok: false,
      status: 127,
      stdout: '',
      stderr:
        'io.github.awesome-os.cap-noqtis not found; install sibling ../cap-noqtis or inject a NoqtisSealer.',
      binary: 'noqtis',
      provider: 'io.github.awesome-os.cap-noqtis',
      algorithm,
      operation: 'seal',
      targetDir,
    };
  }

  const res = sealer['noqtis.seal'](keyFile, targetDir, options.binaryPath);
  return {
    ...res,
    provider: 'io.github.awesome-os.cap-noqtis',
    algorithm,
    operation: 'seal',
    targetDir,
  };
}

export async function verifyForensicCapsule(
  pubKeyFile: string,
  targetDir: string,
  options: ForensicCapsuleSealOptions = {},
): Promise<ForensicCapsuleSealResult> {
  const algorithm: ForensicSealAlgorithm = options.algorithm ?? 'ML-DSA-65';
  const sealer = options.sealer ?? (await resolveNoqtisSealer());
  if (!sealer) {
    return {
      ok: false,
      status: 127,
      stdout: '',
      stderr:
        'io.github.awesome-os.cap-noqtis not found; install sibling ../cap-noqtis or inject a NoqtisSealer.',
      binary: 'noqtis',
      provider: 'io.github.awesome-os.cap-noqtis',
      algorithm,
      operation: 'verify',
      targetDir,
    };
  }

  const res = sealer['noqtis.check'](pubKeyFile, targetDir, options.binaryPath);
  return {
    ...res,
    provider: 'io.github.awesome-os.cap-noqtis',
    algorithm,
    operation: 'verify',
    targetDir,
  };
}
