/* Renderer shared by the installed CLI and the portable HTML report. */
(() => {
  "use strict";
  let engine;
  const sheetSize = 16;
  const detailLimit = 48;

  function partition(model, ids) {
    if (ids.length <= detailLimit) return [ids];
    const groups = new Map();
    for (const id of ids) {
      const row = model.rows[id];
      const key = JSON.stringify([row.depth, row.family]);
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push(id);
    }
    const pages = [];
    for (const [, group] of [...groups].sort(([a], [b]) => a.localeCompare(b, "en", { numeric: true }))) {
      for (let start = 0; start < group.length; start += sheetSize) {
        pages.push(group.slice(start, start + sheetSize));
      }
    }
    return pages;
  }

  function scopeLabel(options, count, total) {
    const scope = options.scope || "";
    let label = scope === "initial" ? "Requested selection" : scope;
    if (scope.startsWith("layer:")) label = scope.slice(6).replaceAll("_", " ") + " · " + options.verdict;
    if (scope.startsWith("gate:")) label = "Cumulative gate " + (Number(scope.slice(5)) + 1);
    if (options.sheet)
      label += " · sheet " + options.sheet + " / " + options.sheets + " · " + count + " of " + total;
    return label;
  }

  async function draw(kind, model, ids, options, route, total) {
    const configuration = {
      ...options,
      steps: route.steps,
      occurrences: route.occurrences,
      supportIds: route.supportIds,
      scope: scopeLabel(options, ids.length, total),
      effectiveSeeds: route.effectiveSeeds,
    };
    if (kind !== "state-network" && kind !== "reaction-network") {
      return renderScience(kind, model, ids, configuration);
    }
    if (!ids.length) {
      return { svg: null, reason: route.reason || "No channels in the selection.", total: 0, mapped: 0 };
    }
    if (kind === "reaction-network" && ids.length > detailLimit) {
      return {
        svg: null,
        reason: "Open the reaction sheets in the report for this selection.",
        total: ids.length,
        mapped: 0,
      };
    }
    if (!engine) engine = globalThis.Viz.instance();
    const graph = await engine;
    const dot = networkDot(kind, model, ids, configuration);
    const output = graph.renderString(dot, { format: "svg", engine: "dot" });
    // SVG user units are CSS pixels. Graphviz emits typographic points on the root.
    const svg = output.replace(/<svg\b[^>]*>/, (opening) =>
      opening.replace(
        /\b(width|height)="([\d.]+)pt"/g,
        (_, attr, points) => attr + '="' + (Number(points) * 96) / 72 + '"',
      ),
    );
    const mapped =
      kind === "state-network" ? ids.filter((id) => !model.rows[id].ambiguous).length : ids.length;
    const omissions =
      mapped < ids.length
        ? { "Multiple inputs and outputs require the species–reaction network.": ids.length - mapped }
        : {};
    return { svg, reason: "", total: ids.length, mapped, omissions };
  }

  function documentSvg(rendered, kind, model, ids, options, route, totalSelected) {
    if (!rendered.svg) return rendered;
    // Metadata is JSON text within SVG, never interpreted as markup.
    const metadata = {
      kind,
      case: model.name,
      scope: options.scope,
      selection: options,
      selected: totalSelected,
      shown: ids.length,
      mapped: rendered.mapped,
      source: model.source || null,
      conditions: model.conditions,
      route_status: route.status,
      reaction_ids: ids,
      omissions: rendered.omissions || {},
    };
    if (route.steps) {
      metadata.steps = Object.fromEntries(ids.map((id) => [id, route.steps[id]]));
      const shown = new Set(ids);
      metadata.occurrences = Object.fromEntries(
        Object.entries(route.occurrences || {}).filter(([id]) => shown.has(id)),
      );
      metadata.support = route.supportIds.filter((id) => shown.has(id));
      metadata.unresolved = route.unresolvedIds.filter((id) => shown.has(id));
      metadata.effective_supplies = route.effectiveSeeds;
    }
    delete metadata.selection.ids; // selection IDs are already recorded below.
    const value = JSON.stringify(metadata).replaceAll("&", "&amp;").replaceAll("<", "&lt;");
    const svg = rendered.svg.replace(
      /(<svg\b[^>]*>)/,
      (_whole, opening) => opening + '<metadata id="reactgen-selection">' + value + "</metadata>",
    );
    return { ...rendered, svg };
  }

  async function figure(kind, model, ids, options, route, totalSelected = ids.length) {
    const rendered = await draw(kind, model, ids, options, route, totalSelected);
    if (!rendered.svg && route.reason) {
      const blocked = Object.entries(route.blocked || {});
      const summary = blocked.map(([id, why]) => id + " " + JSON.stringify(why)).join(", ");
      return { ...rendered, reason: route.reason + (summary ? " Blocked producers: " + summary : "") };
    }
    return documentSvg(rendered, kind, model, ids, { ...options }, route, totalSelected);
  }

  globalThis.FigureRenderer = { figure, partition, detailLimit };
})();
