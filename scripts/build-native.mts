#!/usr/bin/env node
/**
 * @file scripts/build-native.mts
 * @description Compiles the C++17 `libcrimlab` shared library (`libcrimlab.so`)
 * using CMake + Clang++ + LLD (and `ccache` when available), verifies the ELF64
 * header, computes SHA-256, and copies outputs into `dist/`.
 */
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { copyFileSync, existsSync, mkdirSync, readdirSync, readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { getCmakeConfigureArgs } from '../cap/index.mts';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');

function hasTool(cmd: string): boolean {
  return spawnSync(cmd, ['--version'], { stdio: 'ignore' }).status === 0;
}

function isElf64Buffer(bytes: Buffer): boolean {
  return (
    bytes.byteLength >= 64 &&
    bytes[0] === 0x7f &&
    bytes[1] === 0x45 &&
    bytes[2] === 0x4c &&
    bytes[3] === 0x46 &&
    bytes[4] === 0x02
  );
}

const buildDir = join(root, 'build', 'release');
const distDir = join(root, 'dist');
mkdirSync(distDir, { recursive: true });

const compiler = process.env.CXX || 'clang++';
const useLld = hasTool('ld.lld');
const useCcache = hasTool('ccache');

const configureArgs = getCmakeConfigureArgs({
  sourceDir: root,
  buildDir,
  buildType: 'Release',
  compiler,
  useLld,
  useCcache,
});

const cfg = spawnSync('cmake', configureArgs, { cwd: root, stdio: 'inherit' });
if (cfg.status !== 0) {
  throw new Error(`CMake configure failed with exit code ${cfg.status}`);
}

const build = spawnSync('cmake', ['--build', buildDir, '--target', 'crimlab', '--parallel'], {
  cwd: root,
  stdio: 'inherit',
});
if (build.status !== 0) {
  throw new Error(`CMake build failed with exit code ${build.status}`);
}

function findSharedLib(dir: string): string | null {
  const direct = join(dir, 'libcrimlab.so');
  if (existsSync(direct)) return direct;
  if (!existsSync(dir)) return null;
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    if (/^libcrimlab\.(so(\.\d+)*|dylib|dll)$/.test(entry.name)) {
      return join(dir, entry.name);
    }
  }
  return null;
}

const libPath = findSharedLib(buildDir);
if (!libPath) {
  throw new Error(`Built shared library libcrimlab not found in ${buildDir}`);
}

const outName = libPath.includes('.so')
  ? 'libcrimlab.so'
  : libPath.endsWith('.dylib')
    ? 'libcrimlab.dylib'
    : 'libcrimlab.dll';
const dst = join(distDir, outName);
copyFileSync(libPath, dst);

const bytes = readFileSync(dst);
const elf64 = isElf64Buffer(bytes);
const sha256 = createHash('sha256').update(bytes).digest('hex');

if (process.platform === 'linux' && !elf64) {
  throw new Error(`Expected ELF64 shared library at ${dst}, but ELF64 magic check failed.`);
}

console.log(
  JSON.stringify({
    ok: true,
    compiler,
    useLld,
    useCcache,
    artifact: {
      path: dst,
      name: outName,
      bytes: bytes.byteLength,
      sha256,
      elf64,
    },
  }),
);
