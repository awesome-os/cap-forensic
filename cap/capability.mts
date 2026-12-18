/**
 * @file cap/capability.mts
 * @description Native Capability entrypoint (`io.github.awesome-os.cap-forensic`).
 */
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  FORENSIC_FAMILIES,
  getCmakeConfigureArgs,
  resolveNoqtisSealer,
  sealForensicCapsule,
  verifyForensicCapsule,
  type CmakeConfigureOptions,
  type ForensicCapsuleSealOptions,
  type ForensicCapsuleSealResult,
  type ForensicFamilyId,
  type ForensicFamilySpec,
  type ForensicSealAlgorithm,
  type NoqtisSealer,
  type NoqtisSealResult,
} from './index.mts';

export {
  FORENSIC_FAMILIES,
  getCmakeConfigureArgs,
  resolveNoqtisSealer,
  sealForensicCapsule,
  verifyForensicCapsule,
  type CmakeConfigureOptions,
  type ForensicCapsuleSealOptions,
  type ForensicCapsuleSealResult,
  type ForensicFamilyId,
  type ForensicFamilySpec,
  type ForensicSealAlgorithm,
  type NoqtisSealer,
  type NoqtisSealResult,
};

const root = join(dirname(fileURLToPath(import.meta.url)), '..');

export const capabilityManifest = JSON.parse(
  readFileSync(join(root, 'manifest.json'), 'utf8'),
) as Record<string, unknown>;

export function createForensicCapability(defaultSealer?: NoqtisSealer) {
  return {
    'forensic.families': (id?: ForensicFamilyId) =>
      id ? FORENSIC_FAMILIES.filter((f) => f.id === id) : [...FORENSIC_FAMILIES],
    'forensic.cmakeArgs': (options?: CmakeConfigureOptions) => getCmakeConfigureArgs(options),
    'forensic.sealCapsule': (
      keyFile: string,
      targetDir: string,
      options?: ForensicCapsuleSealOptions,
    ) =>
      sealForensicCapsule(keyFile, targetDir, {
        sealer: defaultSealer,
        ...options,
      }),
    'forensic.verifyCapsule': (
      pubKeyFile: string,
      targetDir: string,
      options?: ForensicCapsuleSealOptions,
    ) =>
      verifyForensicCapsule(pubKeyFile, targetDir, {
        sealer: defaultSealer,
        ...options,
      }),
  };
}
