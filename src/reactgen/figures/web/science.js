/* Scientific SVGs from qualified saved values. Shared by the exporter and the offline viewer. */
(() => {
  "use strict";
  const ink = "#20313b",
    muted = "#506570",
    grid = "#dce4e6";
  const families = { electron: "#186896", ion: "#b04e21", neutral: "#287647", surface: "#80528a" };
  const verdicts = {
    pass: ["Pass", "#185a77"],
    fail: ["Fail", "#c25437"],
    unknown: ["Unresolved", "#c3983b"],
    not_applicable: ["Not applicable", "#c4ced0"],
    missing: ["Not recorded", "#e8e6de"],
  };
  const measures = {
    conservation: "Element / charge",
    consistency: "Equation",
    state: "State support",
    identity: "Identity",
    electron_binding: "Electron binding",
    standard_enthalpy: "Standard enthalpy",
    standard_gibbs: "Standard Gibbs energy",
    penning_collision: "Penning ionization",
    thermochemistry: "Reference enthalpy",
    energy: "Allowed COM energies",
    energy_relation: "Process energy",
    collision: "Incident energy",
    collision_comparison: "Collision comparison",
    rate_coefficient: "Rate coefficient",
    cross_section: "Cross section",
    reaction_evidence: "Reaction evidence",
  };
  const esc = (v) =>
    String(v ?? "").replace(
      /[&<>"']/g,
      (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&apos;" })[c],
    );
  const number = (v) => Number(v.toPrecision(5)).toString();
  const titleCase = (s) => s.charAt(0).toUpperCase() + s.slice(1);
  const text = (x, y, s, size = 14, anchor = "start", attrs = "") =>
    '<text x="' +
    x +
    '" y="' +
    y +
    '" font-size="' +
    size +
    '" text-anchor="' +
    anchor +
    '" ' +
    attrs +
    ">" +
    esc(s) +
    "</text>";
  const line = (x, y, x2, y2, color = ink, width = 1, attrs = "") =>
    '<line x1="' +
    x +
    '" y1="' +
    y +
    '" x2="' +
    x2 +
    '" y2="' +
    y2 +
    '" stroke="' +
    color +
    '" stroke-width="' +
    width +
    '" ' +
    attrs +
    "/>";
  const rect = (x, y, w, h, fill) =>
    '<rect x="' + x + '" y="' + y + '" width="' + w + '" height="' + h + '" fill="' + fill + '"/>';
  const ordinate = (x, y, s) =>
    '<g transform="translate(' + x + " " + y + ') rotate(-90)">' + text(0, 0, s, 15, "middle") + "</g>";
  const group = (ids, tooltip, marks) =>
    '<g data-rids="' + esc(ids.join(" ")) + '"><title>' + esc(tooltip) + "</title>" + marks + "</g>";
  function groupBy(items, key) {
    const groups = new Map();
    for (const item of items) {
      const k = key(item);
      if (!groups.has(k)) groups.set(k, []);
      groups.get(k).push(item);
    }
    return groups;
  }
  function figure(title, caption, width, height, body, opts) {
    if (opts.scope) caption = titleCase(opts.scope) + " · " + caption;
    return (
      '<svg xmlns="http://www.w3.org/2000/svg" width="' +
      width +
      '" height="' +
      height +
      '" viewBox="0 0 ' +
      width +
      " " +
      height +
      '" font-family="Arial,Helvetica,sans-serif" fill="' +
      ink +
      '" role="img"><title>' +
      esc(title) +
      "</title><desc>" +
      esc(caption) +
      "</desc>" +
      rect(0, 0, width, height, "white") +
      text(24, 30, title, 22, "start", 'font-weight="600"') +
      text(width - 24, 29, caption, 13, "end", 'fill="' + muted + '"') +
      body +
      "</svg>"
    );
  }
  function step(row, id, opts) {
    return opts.steps?.[id] ?? row.depth;
  }
  // Collapse only exceptionally wide empty energy intervals. Break marks are drawn at every cut.
  function energyScale(values, top, bottom) {
    const levels = [...new Set(values)].sort((a, b) => a - b);
    const gaps = levels.slice(1).map((e, i) => e - levels[i]);
    const sorted = [...gaps].sort((a, b) => a - b);
    const limit = sorted[Math.floor((sorted.length - 1) / 2)] * 5;
    const units = [0],
      cuts = [];
    for (let i = 0; i < gaps.length; i++) {
      const cut = levels.length >= 5 && gaps[i] > limit && gaps[i] > (levels.at(-1) - levels[0]) * 0.15;
      units.push(units[i] + (cut ? limit * 0.42 : gaps[i]));
      if (cut) cuts.push(i);
    }
    const span = units.at(-1),
      yunit = (u) => (span ? bottom - 10 - ((bottom - top - 22) * u) / span : (bottom + top) / 2);
    const coord = new Map(levels.map((v, i) => [v, yunit(units[i])]));
    return { levels, at: (v) => coord.get(v), cuts: cuts.map((i) => yunit((units[i + 1] + units[i]) / 2)) };
  }
  function yTicks(scale, left, right) {
    let svg = "",
      previous = Infinity;
    for (const v of scale.levels) {
      const y = scale.at(v);
      if (previous - y < 21) continue;
      previous = y;
      svg +=
        line(left, y, right, y, grid, 0.8) +
        line(left - 4, y, left, y) +
        text(left - 8, y + 4, number(v), 12, "end");
    }
    return svg;
  }
  function breakMarks(scale, left, right) {
    let svg = "";
    for (const y of scale.cuts) {
      svg += rect(left - 1, y - 2, right - left + 2, 4, "white");
      svg += line(left - 4, y + 2, left + 4, y - 2) + line(left - 4, y + 6, left + 4, y + 2);
    }
    return svg;
  }
  function familyLegend(rows, y) {
    let x = 26,
      svg = "";
    for (const key of Object.keys(families))
      if (rows.some((r) => r.family === key)) {
        svg +=
          line(x, y, x + 24, y, families[key], 1.9, 'stroke-dasharray="5 3"') +
          text(x + 30, y + 4, titleCase(key), 13);
        x += key.length * 7 + 50;
      }
    return svg;
  }
  function profilePanel(rows, basis, top, opts) {
    const L = 89,
      R = 866,
      T = top + 41,
      B = top + 361;
    const steps = [...new Set(rows.flatMap((r) => [r.step - 1, r.step]))].sort((a, b) => a - b);
    const low = steps[0],
      high = steps.at(-1),
      x = (i) => L + 78 + ((i - low) * (R - L - 155)) / (high - low);
    const scale = energyScale(
      rows.flatMap((r) => [r.left, r.right]),
      T,
      B,
    );
    const plateau = Math.min(38, (x(high) - x(low)) / (3.3 * (high - low)));
    let svg =
      text(L, top + 16, basis, 13, "start", 'fill="' + muted + '"') +
      yTicks(scale, L, R) +
      line(L, T, L, B) +
      line(L, B, R, B) +
      ordinate(19, (T + B) / 2, "Endpoint energy (eV)");
    for (const s of steps) svg += line(x(s), B, x(s), B + 4) + text(x(s), B + 20, s, 13, "middle");
    const marks = new Map();
    const groups = groupBy(rows, (r) => JSON.stringify([r.step, r.left, r.right]));
    for (const r of rows)
      for (const [s, v, label] of [
        [r.step - 1, r.left, r.a],
        [r.step, r.right, r.b],
      ]) {
        const key = JSON.stringify([s, v]);
        if (!marks.has(key)) marks.set(key, { s, v, labels: new Set() });
        marks.get(key).labels.add(label);
      }
    const chain = opts.continuous;
    for (const items of groups.values()) {
      const r = items[0],
        x1 = x(r.step - 1) + plateau,
        x2 = x(r.step) - plateau,
        y1 = scale.at(r.left),
        y2 = scale.at(r.right);
      const fs = [...new Set(items.map((i) => i.family))];
      let edges = "";
      fs.forEach((f, i) => {
        edges += line(
          x1,
          y1,
          x2,
          y2,
          families[f] || muted,
          1.85,
          'stroke-dasharray="5 ' +
            (fs.length === 1 ? 3 : 5 * (fs.length - 1)) +
            '" stroke-dashoffset="' +
            -5 * i +
            '"',
        );
      });
      edges += line(x1, y1, x2, y2, "transparent", 8);
      if (items.length > 1 && groups.size < 60)
        edges += text((x1 + x2) / 2 + 7, (y1 + y2) / 2 - 5, "×" + items.length, 12, "middle");
      if (chain && r.right !== r.left) {
        const sx = x2 - 12;
        edges +=
          line(sx, y1, sx, y2, muted, 0.8) +
          line(sx - 3, y1, sx + 3, y1, muted) +
          line(sx - 3, y2, sx + 3, y2, muted) +
          text(
            sx + 7,
            (y1 + y2) / 2 + 4,
            (r.right > r.left ? "+" : "−") + number(Math.abs(r.right - r.left)) + " eV",
            13,
          );
      }
      svg += group(
        items.map((i) => i.id),
        items.map((i) => i.equation + " · " + i.id).join("\n"),
        edges,
      );
    }
    svg += breakMarks(scale, L, R);
    for (const list of groupBy([...marks.values()], (m) => m.s).values()) {
      let prior = -Infinity;
      for (const m of list.sort((a, b) => b.v - a.v)) {
        const y = scale.at(m.v),
          cx = x(m.s),
          label = [...m.labels].join(" / ");
        svg +=
          "<g><title>" +
          esc(label + " · " + number(m.v) + " eV") +
          "</title>" +
          line(cx - plateau, y, cx + plateau, y, ink, 2.3);
        if (y - prior >= 19 && label.length < 36) {
          svg += text(cx, y - 6, label, 13, "middle");
          prior = y;
        }
        svg += "</g>";
      }
    }
    return (
      svg +
      text(
        (L + R) / 2,
        B + 42,
        opts.steps ? "Reaction progress (step)" : "Reaction progress (search depth)",
        15,
        "middle",
      )
    );
  }
  // At each step keep unused coreactants AND earlier products in the same
  // inventory. For A+B→I, I+C→P this plots A+B+C → I+C → P. Tied routes
  // are alternatives and cannot be added as if they were sequential reactions.
  function continuousProfile(model, rows, opts) {
    if (!opts.target || !rows.length) return false;
    const availableBases = (r) => [r.basis, ...(r.other_bases ?? [])];
    const basis = availableBases(rows[0]).find((b) => rows.every((r) => availableBases(r).includes(b)));
    if (!basis) return false;
    const sequence = [...rows].sort((a, b) => a.step - b.step);
    if (
      sequence.some(
        (r, i) =>
          r.step !== i + 1 ||
          model.rows[r.id].stabilization ||
          model.rows[r.id].assessments.conservation?.verdict !== "pass",
      )
    )
      return false;
    const seeds = new Set(opts.effectiveSeeds);
    const initial = new Map(),
      inventory = new Map();
    const set = (stock, id, delta) => stock.set(id, (stock.get(id) || 0) + delta);
    for (const r of sequence) {
      const edge = model.rows[r.id];
      for (const [id, n] of edge.left) {
        const deficit = n - (inventory.get(id) || 0);
        if (deficit > 1e-10) {
          if (!seeds.has(id)) return false;
          set(initial, id, deficit);
          set(inventory, id, deficit);
        }
        set(inventory, id, -n);
      }
      for (const [id, n] of edge.right) set(inventory, id, n);
    }
    const energy = model.science.state_energies[basis];
    const snapshot = (stock) => {
      const terms = [...stock].filter(([, n]) => n > 1e-10).sort(([a], [b]) => a.localeCompare(b));
      const heavy = terms.filter(([id]) => id !== "e");
      return {
        energy: terms.reduce((v, [id, n]) => v + n * energy[id], 0),
        label: (heavy.length ? heavy : terms)
          .map(([id, n]) => (n === 1 ? "" : number(n) + " ") + model.path.states[id])
          .join(" + "),
      };
    };
    let start = snapshot(initial);
    for (const r of sequence) {
      const edge = model.rows[r.id];
      for (const [id, n] of edge.left) set(initial, id, -n);
      for (const [id, n] of edge.right) set(initial, id, n);
      const end = snapshot(initial);
      Object.assign(r, { a: start.label, b: end.label, left: start.energy, right: end.energy, basis });
      start = end;
    }
    return true;
  }
  function energyFigure(model, ids, opts) {
    const data = model.science,
      rows = [],
      omissions = {};
    for (const id of ids) {
      const row = model.rows[id],
        e = data.endpoints[id],
        s = step(row, id, opts);
      if (!e || !(s > 0)) {
        const reason = e ? "Inspection-only reaction" : data.missing[id] || "No common endpoint energy";
        omissions[reason] = (omissions[reason] || 0) + 1;
        continue;
      }
      for (const occurrence of opts.occurrences?.[id] ?? [s])
        rows.push({ ...e, id, step: occurrence, family: row.family, equation: row.equation });
    }
    if (!rows.length) return absent(ids, "No comparable endpoint energies", omissions);
    const mapped = new Set(rows.map((r) => r.id)).size;
    const continuous = mapped === ids.length && continuousProfile(model, rows, opts);
    const frames = groupBy(rows, (r) =>
      opts.target && !continuous ? "Channel endpoints, step " + r.step + " · " + r.basis : r.basis,
    );
    let content = "",
      top = 53;
    for (const [frame, list] of frames) {
      content += profilePanel(list, frame, top, { ...opts, continuous });
      top += 419;
    }
    content += familyLegend(rows, top + 4);
    const name = model.name + " reaction energy profiles",
      caption = mapped + " / " + ids.length + " channels";
    return {
      svg: figure(name, caption, 900, top + 23, content, opts),
      reason: "",
      mapped,
      total: ids.length,
      omissions,
    };
  }
  function absent(ids, reason, omissions = {}) {
    return { svg: null, reason, mapped: 0, total: ids.length, omissions };
  }
  function levelPanel(model, ids, header, top) {
    const levels = model.science.levels,
      tx = model.science.transitions;
    const participants = [...new Set(ids.flatMap((id) => tx[id]))],
      entries = participants.map((id) => levels[id]);
    const T = top + 41,
      B = top + 325,
      L = 95,
      R = 850;
    const js = [...new Set(entries.map((v) => v[0]))].sort((a, b) => a - b);
    const x = (j) => L + 87 + (R - L - 180) * (js.length === 1 ? 0.5 : (j - js[0]) / (js.at(-1) - js[0]));
    const scale = energyScale(
      entries.map((q) => q[1]),
      T,
      B,
    );
    let svg =
      text(L, top + 15, header, 15, "start", 'font-weight="600"') +
      yTicks(scale, L, R) +
      line(L, T, L, B) +
      line(L, B, R, B) +
      ordinate(20, (T + B) / 2, "Level energy (eV)");
    const byTransition = groupBy(ids, (id) => JSON.stringify(tx[id]));
    let i = 0;
    for (const list of byTransition.values()) {
      const [a, b] = tx[list[0]].map((s) => levels[s]);
      const shift = ((i++ % 5) - 2) * 5,
        x1 = x(a[0]) + shift,
        x2 = x(b[0]) + shift + 4;
      svg += group(
        list,
        list.map((id) => model.rows[id].equation + " · " + id).join("\n"),
        line(
          x1,
          scale.at(a[1]),
          x2,
          scale.at(b[1]),
          families.electron,
          1.6,
          'marker-end="url(#transition-arrow)"',
        ),
      );
    }
    svg += breakMarks(scale, L, R);
    for (const key of participants) {
      const [j, e, label] = levels[key],
        xx = x(j),
        yy = scale.at(e);
      svg += line(xx - 27, yy, xx + 27, yy, ink, 2.3) + text(xx + 31, yy + 3, label, 13);
    }
    for (const j of js) svg += line(x(j), B, x(j), B + 4) + text(x(j), B + 20, j, 13, "middle");
    return svg + text((L + R) / 2, B + 43, "Total angular momentum J", 15, "middle");
  }
  function levelFigure(model, ids, opts) {
    const valid = ids.filter((id) => model.science.transitions[id]);
    const omission = "Requires two resolved atomic levels below a known ionization limit with assigned J";
    const omissions = {};
    for (const id of ids)
      if (!model.science.transitions[id]) {
        const reason = model.science.level_missing[id];
        omissions[reason] = (omissions[reason] || 0) + 1;
      }
    if (!valid.length) return absent(ids, omission, omissions);
    const panels = groupBy(valid, (id) => model.science.entrance[id]);
    let svg =
      '<defs><marker id="transition-arrow" viewBox="0 0 7 6" refX="7" refY="3" markerWidth="7" markerHeight="6" orient="auto"><path d="M0,0L7,3L0,6z" fill="' +
      families.electron +
      '"/></marker></defs>';
    let top = 56;
    for (const [key, items] of panels) {
      svg += levelPanel(model, items, key, top);
      top += 389;
    }
    svg += text(24, top + 4, "Zero energy: ground level of each ionization stage", 13);
    return {
      svg: figure(
        model.name + " bound-state transitions",
        valid.length + " / " + ids.length + " channels",
        900,
        top + 23,
        svg,
        opts,
      ),
      reason: "",
      total: ids.length,
      mapped: valid.length,
      omissions,
    };
  }
  function tickStep(max) {
    const base = Math.pow(10, Math.floor(Math.log10(max / 4 || 1)));
    return Math.max(1, ([1, 2, 5, 10].find((v) => v * base >= max / 4) || 10) * base);
  }
  function outcomeFigure(model, ids, opts) {
    if (!ids.length) return absent(ids, "No reaction channels in selection");
    const layers = model.layers.filter((k) => measures[k] && ids.some((id) => model.rows[id].assessments[k]));
    const showIncident = layers.includes("collision");
    const eligible = ids.filter((id) => ["pass", "fail", "unknown"].includes(model.rows[id].assessments.collision?.verdict));
    const byPair = groupBy(eligible, (id) =>
      JSON.stringify([model.rows[id].depth, model.science.entrance[id]]),
    );
    const sorted = [...byPair.entries()].sort(
      (a, b) => model.rows[a[1][0]].depth - model.rows[b[1][0]].depth || a[0].localeCompare(b[0]),
    );
    const W = showIncident ? 1030 : 610,
      height = Math.max(354, 170 + layers.length * 29, 184 + sorted.length * 50);
    const L = 153,
      R = showIncident ? 467 : W - 26,
      X = 795,
      Y = height - 55,
      rr = 1005;
    let svg = showIncident
      ? text(22, 71, "(a)  Screening outcomes", 16, "start", 'font-weight="600"') + text(
        500,
        71,
        "(b)  Incident energy by entrance pair  ·  n = " + eligible.length,
        16,
        "start",
        'font-weight="600"',
      ) : "";
    const keys = Object.keys(verdicts),
      legendKeys = keys.filter(
        (k) => k !== "missing" || layers.some((l) => ids.some((id) => !model.rows[id].assessments[l])),
      );
    let lx = 22;
    for (const k of legendKeys) {
      const [label, c] = verdicts[k];
      svg += rect(lx, 45, 12, 9, c) + text(lx + 17, 54, label, 12);
      lx += 35 + label.length * 6.5;
    }
    for (let p = 0; p <= 100; p += 25) {
      const xx = L + ((R - L) * p) / 100;
      svg += line(xx, 91, xx, Y, grid, 0.8) + text(xx, Y + 18, p, 12, "middle");
    }
    layers.forEach((layer, i) => {
      const y = 105 + (i * (Y - 114)) / Math.max(1, layers.length - 1),
        counts = {};
      let x = L;
      for (const id of ids) {
        const v = model.rows[id].assessments[layer]?.verdict || "missing";
        counts[v] = (counts[v] || 0) + 1;
      }
      svg += text(L - 7, y + (counts.missing ? -1 : 4), measures[layer], 13, "end");
      if (counts.missing)
        svg += text(
          L - 7,
          y + 12,
          ids.length - counts.missing + " recorded",
          10,
          "end",
          'fill="' + muted + '"',
        );
      for (const k of keys) {
        if (!counts[k]) continue;
        const w = ((R - L) * counts[k]) / ids.length;
        svg +=
          "<g><title>" +
          esc(measures[layer] + " · " + verdicts[k][0] + ": " + counts[k] + " / " + ids.length) +
          "</title>" +
          rect(x, y - 8, w, 16, verdicts[k][1]) +
          "</g>";
        x += w;
      }
    });
    svg += line(L, Y, R, Y) + text((L + R) / 2, Y + 40, "Reaction channels (%)", 14, "middle");
    if (showIncident && !sorted.length)
      svg += text(
        (X + rr) / 2,
        139,
        "No applicable channels",
        14,
        "middle",
      );
    else if (sorted.length) {
      const counts = sorted.map(([, list]) =>
        ["pass", "fail", "unknown"].map(
          (k) => list.filter((id) => model.rows[id].assessments.collision?.verdict === k).length,
        ),
      );
      const max = Math.max(1, ...counts.map((v) => Math.max(...v))),
        tick = tickStep(max),
        cap = Math.ceil(max / tick) * tick;
      for (let v = 0; v <= cap; v += tick) {
        const xx = X + ((rr - X) * v) / cap;
        svg += line(xx, 91, xx, Y, grid, 0.8) + text(xx, Y + 18, v, 12, "middle");
      }
      sorted.forEach(([, list], i) => {
        const id = list[0],
          y = 109 + i * 50,
          pair = model.science.entrance[id];
        svg +=
          text(X - 7, y, pair, 12, "end") +
          text(X - 7, y + 15, "Depth " + model.rows[id].depth, 11, "end", 'fill="' + muted + '"');
        ["pass", "fail", "unknown"].forEach((k, j) => {
          const n = counts[i][j];
          if (n)
            svg +=
              "<g><title>" +
              esc(verdicts[k][0] + " · " + n + (n === 1 ? " channel" : " channels")) +
              "</title>" +
              rect(X, y - 9 + j * 8, ((rr - X) * n) / cap, 6, verdicts[k][1]) +
              "</g>";
        });
      });
      svg += line(X, Y, rr, Y) + text((X + rr) / 2, Y + 40, "Reaction channels", 14, "middle");
    }
    return {
      svg: figure(
        model.name + " screening outcomes",
        "n = " + ids.length + " channels",
        W,
        height,
        svg,
        opts,
      ),
      reason: "",
      mapped: ids.length,
      total: ids.length,
      omissions: {},
    };
  }
  globalThis.renderScience = function (kind, model, selection, opts = {}) {
    const ids = [...new Set(selection)];
    if (kind === "screening-outcomes") return outcomeFigure(model, ids, opts);
    if (kind === "energy-profile") return energyFigure(model, ids, opts);
    if (kind === "level-diagram") return levelFigure(model, ids, opts);
    throw new Error("Unknown science figure: " + kind);
  };
})();
