#!/usr/bin/env node
// Generates examples/community/: a synthetic five-genome "metagenome" with
// three binning tools whose disagreements are planted on purpose, so the
// example demonstrates every part of the app (reconciliation, contested
// contigs, contamination, split genomes, a fragmentary bin, unbinned contigs).
//
//   node tools/make-community-example.js
//
// Deterministic (seeded RNG), so re-running reproduces the committed files.
// Marker genes are real reference proteins from reference-data/scg40_raw.fasta,
// back-translated with a GC-biased codon choice so each genome also has its own
// composition signature. See examples/community/README.md for the truth table.

const fs = require('fs');
const path = require('path');

const root = path.join(__dirname, '..');
const outDir = path.join(root, 'examples', 'community');

// ---- seeded RNG -----------------------------------------------------------
function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const rand = mulberry32(20261217);
const randInt = (lo, hi) => lo + Math.floor(rand() * (hi - lo + 1));
function shuffle(arr) { for (let i = arr.length - 1; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); [arr[i], arr[j]] = [arr[j], arr[i]]; } return arr; }

// ---- genetic code ---------------------------------------------------------
const BASES = 'TCAG';
const AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
const codonsByAa = new Map();
for (let i = 0; i < 64; i++) {
  const codon = BASES[(i >> 4) & 3] + BASES[(i >> 2) & 3] + BASES[i & 3];
  const aa = AA[i];
  if (!codonsByAa.has(aa)) codonsByAa.set(aa, []);
  codonsByAa.get(aa).push(codon);
}
const gcCount = (s) => (s.match(/[GC]/g) || []).length;

function backTranslate(protein, gc) {
  // weight each synonymous codon by how well its GC matches the genome's GC
  let dna = '';
  for (const aa of protein) {
    const options = codonsByAa.get(aa);
    if (!options) continue; // unknown residue: skip
    const weights = options.map((c) => Math.exp(4 * (gcCount(c) / 3 - 0.5) * (gc - 0.5) * 4 + 0.0));
    const total = weights.reduce((a, b) => a + b, 0);
    let r = rand() * total, k = 0;
    while (k < options.length - 1 && r > weights[k]) { r -= weights[k]; k++; }
    dna += options[k];
  }
  return 'ATG' + dna + 'TAA';
}

function randomDna(len, gc) {
  const out = new Array(len);
  for (let i = 0; i < len; i++) {
    const isGc = rand() < gc;
    out[i] = isGc ? (rand() < 0.5 ? 'G' : 'C') : (rand() < 0.5 ? 'A' : 'T');
  }
  return out.join('');
}

const COMP = { A: 'T', C: 'G', G: 'C', T: 'A' };
const revComp = (s) => s.split('').reverse().map((b) => COMP[b]).join('');

// ---- reference proteins ---------------------------------------------------
const familySequences = new Map(); // family -> [protein]
{
  const text = fs.readFileSync(path.join(root, 'reference-data', 'scg40_raw.fasta'), 'utf8');
  let family = null, seq = [];
  const flush = () => {
    if (family && seq.length) {
      const p = seq.join('');
      if (p.length >= 150 && p.length <= 600 && /^[ACDEFGHIKLMNPQRSTVWY]+$/.test(p)) {
        if (!familySequences.has(family)) familySequences.set(family, []);
        familySequences.get(family).push(p);
      }
    }
    seq = [];
  };
  for (const line of text.split('\n')) {
    if (line.startsWith('>')) { flush(); family = line.slice(1).split('.')[0]; }
    else seq.push(line.trim());
  }
  flush();
}
const families = [...familySequences.keys()].sort();
if (families.length !== 40) throw new Error(`expected 40 families, found ${families.length}`);

// ---- the community --------------------------------------------------------
const GENOMES = [
  { id: 'A', gc: 0.38, nFamilies: 40, depths: [42, 45] },
  { id: 'B', gc: 0.52, nFamilies: 37, depths: [15, 60] },
  { id: 'C', gc: 0.66, nFamilies: 32, depths: [92, 11] },
  { id: 'D', gc: 0.45, nFamilies: 14, depths: [22, 21] },
  { id: 'E', gc: 0.59, nFamilies: 28, depths: [31, 30] },
];

const contigs = []; // {genome, seq, depths}
for (const g of GENOMES) {
  const famSubset = shuffle([...families]).slice(0, g.nFamilies);
  const genes = famSubset.map((f) => {
    const pool = familySequences.get(f);
    const protein = pool[randInt(0, pool.length - 1)];
    const dna = backTranslate(protein, g.gc);
    return rand() < 0.5 ? dna : revComp(dna);
  });

  // One marker gene per contig, deliberately: searchContigForMarkers' margin
  // check compares each family against every other family on the SAME contig,
  // so two real marker genes sharing a contig suppress each other and only the
  // best-scoring one is reported (known limitation, see examples/community/README.md).
  // A fragmented assembly like this one (short contigs, one SCG each) is also
  // realistic for low-coverage populations. Marker-free contigs are added too.
  const extraCount = Math.round(g.nFamilies * 0.35);
  let index = 0;
  const sizeFor = (min, max) => Math.round(Math.exp(Math.log(min) + rand() * (Math.log(max) - Math.log(min))));
  genes.forEach((gene) => {
    const target = sizeFor(1800, 7000);
    const filler = Math.max(400, target - gene.length);
    const left = Math.floor(filler * (0.2 + rand() * 0.6));
    const seq = randomDna(left, g.gc) + gene + randomDna(filler - left, g.gc);
    pushContig(g, seq, index++);
  });
  for (let i = 0; i < extraCount; i++) pushContig(g, randomDna(sizeFor(1500, 9000), g.gc), index++);
}

function pushContig(g, seq, genomeIndex) {
  const jitter = () => +(1 + (rand() - 0.5) * 0.12).toFixed(3);
  contigs.push({ genome: g.id, seq, depths: g.depths.map((d) => +(d * jitter()).toFixed(2)), genomeIndex });
}

// short junk contigs nobody should bin (two stay unreferenced by every tool)
for (let i = 0; i < 6; i++) {
  const gc = 0.3 + rand() * 0.4;
  contigs.push({ genome: 'junk', seq: randomDna(randInt(700, 1600), gc), depths: [+(rand() * 8 + 1).toFixed(2), +(rand() * 8 + 1).toFixed(2)], genomeIndex: i });
}

// name by length, longest first, like an assembler would
contigs.sort((a, b) => b.seq.length - a.seq.length);
contigs.forEach((c, i) => { c.id = `contig_${String(i + 1).padStart(3, '0')}`; });
const byGenome = (id) => contigs.filter((c) => c.genome === id).sort((a, b) => a.genomeIndex - b.genomeIndex);

// ---- binning tools with planted disagreements -----------------------------
const tools = { metabat2: new Map(), maxbin2: new Map(), concoct: new Map() };
const notes = [];
const A = byGenome('A'), B = byGenome('B'), C = byGenome('C'), D = byGenome('D'), E = byGenome('E'), J = byGenome('junk');

// metabat2: near-correct; pulls three genome-B contigs into A's bin (contamination)
A.forEach((c) => tools.metabat2.set(c.id, 'metabat2_1'));
B.forEach((c, i) => tools.metabat2.set(c.id, i < 3 ? 'metabat2_1' : 'metabat2_2'));
C.forEach((c) => tools.metabat2.set(c.id, 'metabat2_3'));
D.forEach((c) => tools.metabat2.set(c.id, 'metabat2_4'));
E.forEach((c) => tools.metabat2.set(c.id, 'metabat2_5'));
J.slice(0, 4).forEach((c, i) => tools.metabat2.set(c.id, i < 2 ? 'metabat2_4' : 'metabat2_2')); // 2 junk left unbinned

// maxbin2: merges D into B, splits C in two, splits E in two, drops two B contigs
A.forEach((c) => tools.maxbin2.set(c.id, 'maxbin2_001'));
B.forEach((c, i) => { if (i >= B.length - 2) return; tools.maxbin2.set(c.id, 'maxbin2_002'); });
C.forEach((c, i) => tools.maxbin2.set(c.id, i % 2 === 0 ? 'maxbin2_003' : 'maxbin2_004'));
D.forEach((c) => tools.maxbin2.set(c.id, 'maxbin2_002'));
E.forEach((c, i) => tools.maxbin2.set(c.id, i < Math.ceil(E.length / 2) ? 'maxbin2_005' : 'maxbin2_006'));
J.slice(0, 4).forEach((c) => tools.maxbin2.set(c.id, 'maxbin2_002'));

// concoct: correct on A, B, E; moves two C contigs into D's bin; scatters a few small contigs
A.forEach((c) => tools.concoct.set(c.id, 'concoct_0'));
B.forEach((c) => tools.concoct.set(c.id, 'concoct_1'));
C.forEach((c, i) => tools.concoct.set(c.id, i < 2 ? 'concoct_3' : 'concoct_2'));
D.forEach((c) => tools.concoct.set(c.id, 'concoct_3'));
E.forEach((c) => tools.concoct.set(c.id, 'concoct_4'));
J.slice(0, 4).forEach((c, i) => tools.concoct.set(c.id, i % 2 ? 'concoct_0' : 'concoct_1'));
{
  const smallestB = B.slice().sort((a, b) => a.seq.length - b.seq.length)[0];
  tools.concoct.set(smallestB.id, 'concoct_0');
}

// ---- write ----------------------------------------------------------------
fs.mkdirSync(outDir, { recursive: true });
const wrap = (s) => s.match(/.{1,60}/g).join('\n');
fs.writeFileSync(path.join(outDir, 'community.fasta'),
  contigs.map((c) => `>${c.id} synthetic length=${c.seq.length}\n${wrap(c.seq)}\n`).join(''));
for (const [tool, map] of Object.entries(tools)) {
  fs.writeFileSync(path.join(outDir, `${tool}.tsv`),
    contigs.filter((c) => map.has(c.id)).map((c) => `${c.id}\t${map.get(c.id)}`).join('\n') + '\n');
}
fs.writeFileSync(path.join(outDir, 'coverage.tsv'),
  'contig\tsample1\tsample2\n' + contigs.map((c) => `${c.id}\t${c.depths.join('\t')}`).join('\n') + '\n');

const truth = ['contig\tgenome\tlength'].concat(contigs.map((c) => `${c.id}\t${c.genome}\t${c.seq.length}`)).join('\n') + '\n';
fs.writeFileSync(path.join(outDir, 'truth.tsv'), truth);

const total = contigs.reduce((a, c) => a + c.seq.length, 0);
console.log(`wrote ${contigs.length} contigs, ${total.toLocaleString()} bp to ${path.relative(root, outDir)}/`);
for (const g of GENOMES) console.log(`  genome ${g.id}: GC ${g.gc}, ${byGenome(g.id).length} contigs, ${g.nFamilies} marker families`);
