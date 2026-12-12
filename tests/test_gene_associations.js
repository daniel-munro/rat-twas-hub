// Run with node --test tests/test_gene_associations.js
const assert = require("node:assert/strict");
const { readFileSync } = require("node:fs");
const { test } = require("node:test");
const vm = require("node:vm");
const { gzipSync } = require("node:zlib");

const script = readFileSync(require.resolve("../jekyll/assets/js/gene-associations.js"), "utf8");
const records = [
  { trait_id: "a", model_num: "2", twas_z: "NA", twas_p: "NA" },
  { trait_id: "a", model_num: "1", twas_z: "-6", twas_p: "1e-9", significant: "TRUE" },
  { trait_id: "b", model_num: "1", twas_z: "0", twas_p: "1" },
  { trait_id: "b", model_num: "2", twas_z: "0.001", twas_p: "NA" },
  { trait_id: "c", model_num: "1", twas_z: "NA", twas_p: "NA" },
  { trait_id: "c", model_num: "2", twas_z: "NA", twas_p: "NA" },
].map((row) => ({ ...row, trait_mean_chisq: "2" }));

test("heatmap loads the download once on expansion and ranks observed scores", async () => {
  let toggle, options, requests = 0;
  const details = { open: false, addEventListener: (_, fn) => { toggle = fn; } };
  const elements = {
    "association-details": details,
    "association-status": {},
    "association-table": { hidden: true },
    "association-download": { href: "G.associations.tsv.gz" },
    assoc: { tHead: { rows: [{ cells: Array(6) }] }, dataset: {} },
  };
  const context = {
    document: { getElementById: (id) => elements[id] },
    fetch(url) {
      requests++;
      assert.equal(url, elements["association-download"].href);
      return new Response(gzipSync("test data"));
    },
    Response, DecompressionStream, console,
    d3: { tsvParse(text) { assert.equal(text, "test data"); return records; } },
    $: () => ({
      DataTable(config) {
        options = config;
        return { columns: { adjust() {} } };
      },
    }),
  };
  vm.runInNewContext(script, context);
  assert.equal(requests, 0);
  details.open = true;
  await Promise.all([toggle(), toggle()]);
  details.open = false;
  await toggle();
  details.open = true;
  await toggle();
  assert.equal(requests, 1);
  assert.equal(elements["association-table"].hidden, false);

  const [a, b, c] = options.data;
  assert.deepEqual([a[1], a[2], a[3]], [18, 36, 36]);
  assert.equal(a[4].significant, true);
  assert.equal(a[5].z, null);
  assert.equal(b[2], 0.0000005);
  assert.equal(b[4].z, 0);
  assert.equal(b[5].z, 0.001);
  assert.deepEqual([c[1], c[2], c[3]], [null, null, null]);
  const display = options.columns[4].render;
  assert.equal(display(a[5], "display"), "—");
  assert.equal(display(b[4], "display"), "0.0");
  assert.equal(display(b[5], "sort"), 0.001);
});
