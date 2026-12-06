/* DOT for the command-line exporter and the offline browser Graphviz engine. */
(() => {
  "use strict";
  const families = {
    electron: ["Electron", "#226aa1"],
    ion: ["Ion", "#be5122"],
    neutral: ["Neutral", "#2f7156"],
    surface: ["Surface", "#714b88"]
  };
  const mechanisms = [
    ["Elastic", "#48535d", ["elastic"]],
    ["Excitation", "#226aa1", ["excitation", "ion_induced_excitation"]],
    ["Level transfer", "#70559a", ["level_transfer"]],
    ["De-excitation", "#25745f", ["deexcitation", "ion_induced_deexcitation", "quenching"]],
    ["Ionization", "#ba4b22", ["ionization", "collision_ionization", "penning_ionization"]],
    ["Charge exchange", "#9c496f", ["charge_exchange", "resonant_charge_exchange"]],
    ["Attachment / detachment", "#82691d", ["attachment", "detachment", "collisional_detachment"]],
    ["Recombination / neutralization", "#795741", ["recombination", "mutual_neutralization"]]
  ];
  const q = (v) => JSON.stringify(String(v));
  const xml = (v) =>
    String(v).replace(
      /[&<>"]/g,
      (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]
    );
  const empty = "∅";

  function projection(edge, showElectron) {
    function participants(side) {
      const heavy = side.filter((s) => s !== "e");
      return showElectron || !heavy.length ? side : heavy;
    }
    if (!edge.consumes.length && !edge.produces.length) {
      const unchanged = participants(edge.left.map(([s]) => s));
      return (unchanged.length ? unchanged : [empty]).map((s) => [s, s]);
    }
    // Do not turn an unchanged collider into the source of a new state, or
    // into the destination of a net loss. The bipartite diagram retains it.
    const source = participants(edge.consumes),
      dest = participants(edge.produces);
    return (source.length ? source : [empty]).flatMap((a) =>
      (dest.length ? dest : [empty]).map((b) => [a, b])
    );
  }
  function color(edge, process) {
    if (!process) return families[edge.family] || [edge.family, "#475863"];
    return (
      mechanisms.find(([, , names]) => names.includes(edge.process)) || [
        edge.process.replaceAll("_", " "),
        "#475863"
      ]
    );
  }

  globalThis.networkDot = function networkDot(kind, model, ids, options = {}) {
    const path = model.path,
      reactionGraph = kind === "reaction-network";
    if (!reactionGraph && kind !== "state-network") throw Error("Unknown network kind: " + kind);
    const keys = [...new Set(ids)].sort(),
      byRank = new Map(),
      grouped = new Map(),
      palette = new Map(),
      lines = [];
    const stages = new Set(),
      identity = new Map(),
      unprojected = [];
    const supports = new Set(options.supportIds || []),
      produced = new Map(),
      required = new Map();
    let ordinal = 0;
    function node(s, stage) {
      const key = JSON.stringify([s, stage]);
      if (!identity.has(key)) {
        const name = "s" + identity.size;
        identity.set(key, name);
        const rank = 2 * stage;
        if (!byRank.has(rank)) byRank.set(rank, []);
        byRank.get(rank).push(name);
        const label = s === "e" ? "e⁻" : Object.hasOwn(path.states, s) ? path.states[s] : s;
        lines.push(`${name} [label=${q(label)},tooltip=${q(s)}];`);
      }
      stages.add(stage);
      return identity.get(key);
    }
    function itemId(group) {
      return q("channel--" + ++ordinal + "--" + group.join("--"));
    }
    function occurrence(index, state, stage) {
      if (!index.has(state)) index.set(state, new Set());
      index.get(state).add(stage);
    }
    function link(a, b, marks, hue, count, tip) {
      const style = marks.every((id) => supports.has(id)) ? "dashed" : "solid";
      lines.push(
        `${a} -> ${b} [id=${itemId(marks)},style=${style},color=${q(hue)},` +
          `fontcolor=${q(hue)},label=${q(count)},tooltip=${q(tip)}];`
      );
    }
    function drawChannel(id, d) {
      const edge = model.rows[id];
      // Inspection-only reactions occupy a separate pair of columns, outside the depth axis.
      const from = d === 0 ? -2 : d - 1,
        to = d === 0 ? -1 : d;
      const [type, hue] = color(edge, options.color === "process");
      palette.set(type, hue);
      const tip = [edge.number, edge.equation, edge.process, edge.stabilization]
        .filter(Boolean)
        .join(" · ");
      if (options.steps) {
        for (const [state] of edge.left) occurrence(required, state, from);
        for (const state of edge.produces) occurrence(produced, state, to);
      }
      if (reactionGraph) {
        const middle = 2 * to - 1,
          r = "r" + edge.number + (options.occurrences?.[id] ? "_step" + d : "");
        if (!byRank.has(middle)) byRank.set(middle, []);
        byRank.get(middle).push(r);
        lines.push(
          `${r} [id=${itemId([id])},shape=hexagon,style=filled,fillcolor=white,` +
            `color=${q(hue)},label=${q(edge.number)},tooltip=${q(tip)}];`
        );
        const left = edge.left.length ? [...edge.left] : [[empty, 1]],
          right = edge.right.length ? [...edge.right] : [[empty, 1]];
        if (edge.thirdBody) {
          left.push(["[third body]", 1]);
          right.push(["[third body]", 1]);
        }
        if (edge.surface) left.push(["[" + edge.surface + "]", 1]);
        for (const [s, n] of left) link(node(s, from), r, [id], hue, n === 1 ? "" : n, tip);
        for (const [s, n] of right) link(r, node(s, to), [id], hue, n === 1 ? "" : n, tip);
      } else if (edge.ambiguous) {
        unprojected.push(id);
      } else {
        const showElectron = [options.target, options.via_state, options.start_state].includes("e");
        for (const [s, t] of projection(edge, showElectron)) {
          const a = node(s, from),
            b = node(t, to),
            key = JSON.stringify([a, b, type, supports.has(id)]);
          if (!grouped.has(key)) grouped.set(key, { a, b, hue, ids: [] });
          grouped.get(key).ids.push(id);
        }
      }
    }
    for (const id of keys) {
      const steps = options.occurrences?.[id] ?? [options.steps?.[id] ?? model.rows[id].depth];
      for (const step of steps) drawChannel(id, step);
    }
    for (const { a, b, hue, ids: marks } of grouped.values()) {
      const labels = marks.map((id) => {
        const edge = model.rows[id];
        return [edge.number, edge.process, edge.stabilization].filter(Boolean).join(" · ");
      });
      const label =
        marks.length === 1
          ? labels[0] + " · " + model.rows[marks[0]].equation
          : marks.length + " channels: " + labels.join(", ");
      link(a, b, marks, hue, marks.length > 1 && grouped.size < 120 ? marks.length : "", label);
    }
    if (unprojected.length) {
      const noun = unprojected.length === 1 ? "channel" : "channels";
      const caption = `${unprojected.length} ${noun} in species–reaction view only`;
      const numbers = unprojected.map((id) => model.rows[id].number).join(", ");
      lines.push(
        `ambiguous [shape=note,id=${itemId(unprojected)},label=${q(caption)},tooltip=${q(numbers)}];`
      );
    }
    let hasAvailability = false;
    for (const s of options.effectiveSeeds || []) occurrence(produced, s, 0);
    for (const [s, needs] of required) {
      // A state reached earlier can participate at a later step. These guides
      // have no reaction ID and never imply a separate reaction.
      const starts = [...(produced.get(s) || [])].sort((a, b) => b - a);
      for (const step of needs) {
        if (!identity.has(JSON.stringify([s, step]))) continue;
        const prior = starts.find((n) => n <= step);
        if (prior === undefined || prior === step) continue;
        if (prior > 0 && !identity.has(JSON.stringify([s, prior]))) continue;
        const a = node(s, prior),
          b = node(s, step);
        lines.push(
          `${a} -> ${b} [style=dotted,color="#838b91",arrowhead=none,weight=.3,` +
            'tooltip="Available from an earlier step"];'
        );
        hasAvailability = true;
      }
    }
    const title = xml(model.name) + " " + (reactionGraph ? "species–reaction network" : "state network");
    const scope = options.scope ? " · " + xml(options.scope) : "";
    const legend = [...palette.entries()]
      .sort(([a], [b]) => a.localeCompare(b))
      .map(([k, v]) => '<FONT COLOR="' + v + '">■</FONT> ' + xml(k));
    const count =
      (unprojected.length ? keys.length - unprojected.length + " / " : "") +
      keys.length +
      " channel" +
      (keys.length === 1 ? "" : "s");
    let label =
      '<TABLE BORDER="0" CELLBORDER="0" CELLPADDING="2"><TR><TD ALIGN="LEFT"><FONT POINT-SIZE="17"><B>' +
      title +
      "</B></FONT></TD></TR>";
    label +=
      '<TR><TD ALIGN="LEFT">' +
      (options.steps ? "Path step" : "Search depth") +
      " · " +
      count +
      scope +
      "</TD></TR>";
    for (let i = 0; i < legend.length; i += 4)
      label += '<TR><TD ALIGN="LEFT">' + legend.slice(i, i + 4).join("    ") + "</TD></TR>";
    if (supports.size || hasAvailability) {
      const styles = [];
      if (supports.size) styles.push("Dashed · supply support");
      if (hasAvailability) styles.push("Dotted · available state");
      label += '<TR><TD ALIGN="LEFT">' + styles.join("    ") + "</TD></TR>";
    }
    label += "</TABLE>";
    const anchor = [];
    for (const stage of [...stages].sort((a, b) => a - b)) {
      const header = "h" + (stage < 0 ? "m" + -stage : stage);
      const text =
        stage === -2 ? "Inspection: inputs" : stage === -1 ? "Inspection: outputs" : String(stage);
      lines.push(`${header} [shape=plaintext,style="",label=${q(text)}];`);
      byRank.get(2 * stage).unshift(header);
      anchor.push(header);
    }
    for (const names of byRank.values()) lines.push("{rank=same; " + names.join("; ") + ";}");
    const minlen = reactionGraph ? 2 : 1;
    for (let i = 1; i < anchor.length; i++)
      lines.push(`${anchor[i - 1]} -> ${anchor[i]} [style=invis,weight=100,minlen=${minlen}];`);
    return [
      "digraph Network {",
      'graph [rankdir=LR,bgcolor=white,fontname="Arial",fontsize=11,labelloc=t,labeljust=l,outputorder=edgesfirst,ranksep=".8",nodesep=".18",splines=' +
        (grouped.size > 120 ? "line" : "spline") +
        ",label=<" +
        label +
        ">];",
      'node [shape=box,style="rounded,filled",fillcolor="#f8fafb",color="#293c46",fontname="Arial",fontsize=12,margin=".10,.04",width=".46",height=".26"];',
      'edge [fontname="Arial",fontsize=9,arrowsize=.63,penwidth=1.1];',
      ...lines,
      "}"
    ].join("\n");
  };
})();
