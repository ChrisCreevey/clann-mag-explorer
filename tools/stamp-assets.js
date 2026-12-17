#!/usr/bin/env node
// Cache-busting for GitHub Pages (which lets browsers cache every file for
// ~10 minutes): appends ?v=<content hash> to each local <script src> and
// <link href> in index.html, so a changed file gets a new URL and a browser
// can never pair a fresh index.html with a stale app.js. Idempotent — run it
// before committing (`node tools/stamp-assets.js`); unchanged files keep the
// same stamp.
const fs = require('fs');
const path = require('path');
const crypto = require('crypto');

const root = path.join(__dirname, '..');
const indexPath = path.join(root, 'index.html');
let html = fs.readFileSync(indexPath, 'utf8');
let changed = 0;

html = html.replace(/(<(?:script|link)\b[^>]*?\b(?:src|href)=")((?:src|styles)\/[^"?]+)(?:\?v=[0-9a-f]+)?(")/g,
  (match, pre, file, post) => {
    const full = path.join(root, file);
    if (!fs.existsSync(full)) return match;
    const hash = crypto.createHash('sha1').update(fs.readFileSync(full)).digest('hex').slice(0, 8);
    changed++;
    return `${pre}${file}?v=${hash}${post}`;
  });

fs.writeFileSync(indexPath, html);
console.log(`stamped ${changed} asset reference(s) in index.html`);
