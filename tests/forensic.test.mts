/**
 * @file tests/forensic.test.mts
 * @description Unit tests for `awesome-os/cap-forensic` C++17 source tree
 * integrity, manifest dependency on `io.github.awesome-os.cap-noqtis`, Clang++
 * + LLD CMake args, and post-quantum evidence capsule sealing delegation.
 */
import assert from 'node:assert/strict';
import { existsSync } from 'node:fs';
import { dirname, join } from 'node:path';
import test from 'node:test';
import { fileURLToPath } from 'node:url';
import {
  FORENSIC_FAMILIES,
  getCmakeConfigureArgs,
  resolveNoqtisSealer,
  sealForensicCapsule,
  verifyForensicCapsule,
  type NoqtisSealer,
} from '../cap/index.mts';
import { capabilityManifest, createForensicCapability } from '../cap/capability.mts';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');

test('Cleaned C++17 libcrimlab core, headers, cli C++ sources, and GPL-3.0 license are intact', () => {
  for (const rel of [
    'CMakeLists.txt',
    'DESCRIPTION',
    'COPYING',
    'LICENSES',
    'NOTICE',
    'SECURITY.md',
    'cmake',
    'src/crimlab.h',
    'cli/jrun.cpp',
    'cli/web.cpp',
    'cli/main.cpp',
  ]) {
    assert.ok(existsSync(join(root, rel)), `missing required C++17 path: ${rel}`);
  }

  for (const stripped of [
    'R',
    'py',
    'bindings',
    'docs',
    'packaging',
    'vignettes',
    'man',
    'inst',
    'fuzz',
    'cli/test.tsv',
    'cli/crimlab-fn.7',
    'cli/fdoc.txt',
    'Dockerfile',
    'NAMESPACE',
  ]) {
    assert.equal(existsSync(join(root, stripped)), false, `upstream bloat should be stripped: ${stripped}`);
  }
});

test('manifest.json declares GPL-3.0-or-later, native-abi isolation, and requires cap-noqtis', () => {
  assert.equal(capabilityManifest.id, 'io.github.awesome-os.cap-forensic');
  assert.equal(capabilityManifest.license, 'GPL-3.0-or-later');
  assert.equal(capabilityManifest.isolation, 'native-abi');
  assert.equal(capabilityManifest.prebuilt, 'prebuilt/manifest');
  assert.ok(
    Array.isArray(capabilityManifest.requires) &&
      capabilityManifest.requires.includes('io.github.awesome-os.cap-noqtis'),
    'manifest.json must require io.github.awesome-os.cap-noqtis',
  );
});

test('FORENSIC_FAMILIES covers all six forensic and sociolegal domains', () => {
  const ids = FORENSIC_FAMILIES.map((f) => f.id);
  assert.deepEqual(ids, [
    'evidence-lr',
    'dna-genotypes',
    'toxicology-eyewitness',
    'disparities-benchmarks',
    'spatial-crime',
    'oversight-reports',
  ]);
  for (const fam of FORENSIC_FAMILIES) {
    assert.ok(fam.methods.length >= 4, `family ${fam.id} should list core methods`);
  }
});

test('getCmakeConfigureArgs produces Clang++ + LLD + ccache flags for libcrimlab', () => {
  const args = getCmakeConfigureArgs({
    sourceDir: '.',
    buildDir: 'build/release',
    compiler: 'clang++',
    useLld: true,
    useCcache: true,
  });
  assert.ok(args.includes('-DCMAKE_BUILD_TYPE=Release'));
  assert.ok(args.includes('-DCMAKE_CXX_COMPILER=clang++'));
  assert.ok(args.includes('-DCMAKE_EXE_LINKER_FLAGS=-fuse-ld=lld'));
  assert.ok(args.includes('-DCMAKE_SHARED_LINKER_FLAGS=-fuse-ld=lld'));
  assert.ok(args.includes('-DCMAKE_CXX_COMPILER_LAUNCHER=ccache'));
});

test('forensic.sealCapsule and forensic.verifyCapsule delegate to cap-noqtis with ML-DSA-65', async () => {
  const calls: Array<{ op: string; key: string; dir: string; bin?: string }> = [];
  const mockSealer: NoqtisSealer = {
    'noqtis.seal': (keyFile, targetDir, binaryPath) => {
      calls.push({ op: 'seal', key: keyFile, dir: targetDir, bin: binaryPath });
      return { ok: true, status: 0, stdout: 'sealed ML-DSA-65', stderr: '', binary: 'noqtis' };
    },
    'noqtis.check': (pubKeyFile, targetDir, binaryPath) => {
      calls.push({ op: 'check', key: pubKeyFile, dir: targetDir, bin: binaryPath });
      return { ok: true, status: 0, stdout: 'verified ML-DSA-65', stderr: '', binary: 'noqtis' };
    },
  };

  const cap = createForensicCapability(mockSealer);
  assert.equal(cap['forensic.families']().length, 6);
  assert.equal(cap['forensic.families']('dna-genotypes').length, 1);
  assert.ok(cap['forensic.cmakeArgs']({ useLld: true }).includes('-DCMAKE_CXX_COMPILER=clang++'));

  const sealed = await cap['forensic.sealCapsule']('/keys/case.sec', '/evidence/case-42');
  assert.equal(sealed.ok, true);
  assert.equal(sealed.algorithm, 'ML-DSA-65');
  assert.equal(sealed.provider, 'io.github.awesome-os.cap-noqtis');
  assert.equal(sealed.operation, 'seal');

  const verified = await cap['forensic.verifyCapsule']('/keys/case.pub', '/evidence/case-42');
  assert.equal(verified.ok, true);
  assert.equal(verified.algorithm, 'ML-DSA-65');
  assert.equal(verified.operation, 'verify');

  assert.deepEqual(calls, [
    { op: 'seal', key: '/keys/case.sec', dir: '/evidence/case-42', bin: undefined },
    { op: 'check', key: '/keys/case.pub', dir: '/evidence/case-42', bin: undefined },
  ]);

  // Direct helper exports also accept an injected sealer
  const direct = await sealForensicCapsule('/keys/k.sec', '/evidence/e1', {
    sealer: mockSealer,
    algorithm: 'ML-DSA-87',
  });
  assert.equal(direct.ok, true);
  assert.equal(direct.algorithm, 'ML-DSA-87');

  const directVerify = await verifyForensicCapsule('/keys/k.pub', '/evidence/e1', {
    sealer: mockSealer,
  });
  assert.equal(directVerify.ok, true);
  assert.equal(directVerify.algorithm, 'ML-DSA-65');
});

test('resolveNoqtisSealer loads sibling ../cap-noqtis capability when present', async () => {
  const siblingCap = join(root, '..', 'cap-noqtis', 'cap', 'capability.mts');
  const sealer = await resolveNoqtisSealer();
  if (existsSync(siblingCap)) {
    assert.ok(sealer !== null, 'expected sibling cap-noqtis sealer to resolve');
    assert.equal(typeof sealer['noqtis.seal'], 'function');
    assert.equal(typeof sealer['noqtis.check'], 'function');
  } else {
    assert.equal(sealer, null);
  }
});
