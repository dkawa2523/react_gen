"use strict";
const fs = require("node:fs");
require("./paths.js");
require("./network.js");
require("./science.js");
require("./renderer.js");

async function main() {
  const { model, ids, options, kinds, exportSheets } = JSON.parse(fs.readFileSync(0, "utf8"));
  if (kinds.some((kind) => kind.endsWith("-network"))) globalThis.Viz = require("./viz.js");
  let route;
  try {
    route = queryPath(model, ids, options);
  } catch (error) {
    if (!(error instanceof queryPath.SelectionError)) throw error;
    process.stderr.write(error.message + "\n");
    process.exitCode = 2;
    return;
  }
  const results = {};
  for (const kind of kinds) {
    if (exportSheets && kind === "reaction-network" && route.ids.length > FigureRenderer.detailLimit) {
      const sheets = [];
      const pages = FigureRenderer.partition(model, route.ids);
      for (const ids of pages) {
        const row = model.rows[ids[0]];
        const settings = { ...options, sheet: sheets.length + 1, sheets: pages.length };
        const rendered = await FigureRenderer.figure(kind, model, ids, settings, route, route.ids.length);
        sheets.push({ svg: rendered.svg, depth: row.depth, family: row.family, count: ids.length });
      }
      results[kind] = { svg: null, total: route.ids.length, mapped: route.ids.length, sheets };
    } else {
      results[kind] = await FigureRenderer.figure(kind, model, route.ids, options, route);
    }
  }
  process.stdout.write(JSON.stringify(results));
}
main().catch((error) => {
  process.stderr.write(error.message + "\n");
  process.exitCode = 1;
});
