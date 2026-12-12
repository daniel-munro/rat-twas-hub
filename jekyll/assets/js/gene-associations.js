// Each trait gets four summary columns followed by one cell per model.
function associationRows(records, modelCount) {
  const traits = new Map();
  for (const record of records) {
    const id = record.trait_id;
    if (!traits.has(id)) {
      traits.set(id, {
        id, name: record.trait_name, baseline: Number(record.trait_mean_chisq),
        scores: Array(modelCount).fill(null), sum: 0, max: null, count: 0,
      });
    }
    const trait = traits.get(id);
    const index = Number(record.model_num) - 1;
    if (!Number.isInteger(index) || index < 0 || index >= modelCount || trait.scores[index]) {
      throw new Error("Association model numbers do not match the gene page");
    }
    const z = record.twas_z === "NA" ? null : Number(record.twas_z);
    trait.scores[index] = { z, p: record.twas_p, significant: record.significant === "TRUE" };
    if (z !== null) {
      trait.sum += z * z;
      trait.max = Math.max(trait.max, z * z);
      trait.count++;
    }
  }
  return Array.from(traits.values(), (trait) => {
    if (trait.scores.includes(null)) throw new Error("Incomplete association table");
    const mean = trait.count ? trait.sum / trait.count : null;
    const ratio = mean !== null && trait.baseline > 0 ? mean / trait.baseline : null;
    return [{ id: trait.id, name: trait.name }, ratio, mean, trait.max, ...trait.scores];
  });
}

function renderStatistic(value, type) {
  if (type !== "display") return value;
  return value === null ? "—" : value.toFixed(1);
}

function styleScore(td, score) {
  td.title = `TWAS Z = ${score.z ?? "NA"}, TWAS P = ${score.p}`;
  if (score.z === null) {
    td.style.backgroundColor = "#e9ecef";
    return;
  }
  const end = score.z < 0 ? [5, 48, 97] : [135, 3, 20];
  const strength = Math.min(Math.abs(score.z) / 10, 1);
  const rgb = end.map((channel) => Math.round(255 + (channel - 255) * strength));
  td.style.backgroundColor = `rgb(${rgb.join(",")})`;
  if (score.significant) {
    td.style.fontWeight = "bold";
    td.style.color = "white";
  }
}

function showAssociations(table, rows) {
  const preview = table.dataset.preview?.split(",");
  function renderTrait(trait, type) {
    if (type !== "display") return trait.name;
    const linked = !preview || preview.includes(trait.id);
    const label = document.createElement(linked ? "a" : "span");
    label.textContent = trait.name;
    if (linked) label.href = table.dataset.traits + encodeURIComponent(trait.id) + "/";
    return label;
  }

  return $(table).DataTable({
    data: rows,
    lengthChange: false,
    paging: false,
    info: false,
    scrollX: true,
    scrollY: 400,
    order: [[1, "desc"]],
    language: { search: '<i class="fa fa-search" aria-hidden="true"></i>' },
    layout: {
      topStart() {
        const hint = document.createElement("div");
        hint.className = "small";
        hint.textContent = "Hover over column headers to see descriptions";
        return hint;
      },
    },
    columns: [
      { className: "dt-left dt-head-left", render: renderTrait },
      ...Array.from({ length: 3 }, () => ({ render: renderStatistic })),
      ...rows[0].slice(4).map(() => ({
        render: (score, type) => renderStatistic(score.z, type),
        createdCell: styleScore,
      })),
    ],
  });
}

async function readAssociations(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Association download failed (${response.status})`);
  // Some servers send Content-Encoding: gzip and the browser already decoded it.
  const blob = await response.blob();
  const bytes = new Uint8Array(await blob.slice(0, 2).arrayBuffer());
  const text = bytes[0] === 31 && bytes[1] === 139
    ? await new Response(blob.stream().pipeThrough(new DecompressionStream("gzip"))).text()
    : await blob.text();
  return d3.tsvParse(text);
}

function setupAssociations() {
  const details = document.getElementById("association-details");
  const status = document.getElementById("association-status");
  const container = document.getElementById("association-table");
  const table = document.getElementById("assoc");
  const modelCount = table.tHead.rows[0].cells.length - 4;
  let loading = false;
  let grid;

  async function open() {
    if (!details.open || loading) return;
    if (grid) {
      grid.columns.adjust();
      return;
    }
    loading = true;
    status.textContent = "Loading associations…";
    try {
      const records = await readAssociations(document.getElementById("association-download").href);
      const rows = associationRows(records, modelCount);
      container.hidden = false;
      grid = showAssociations(table, rows);
      status.textContent = "";
    } catch (error) {
      console.error(error);
      container.hidden = true;
      status.textContent = "Could not load the heatmap. Reopen to retry or download the TSV above.";
    } finally {
      loading = false;
    }
  }

  details.addEventListener("toggle", open);
  open();
}

setupAssociations();
