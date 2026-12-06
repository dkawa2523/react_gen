/* The scientific query and SVG renderers are identical to those used by the CLI. */
(() => {
  "use strict";
  const model = globalThis.figureModel;
  const $ = (id) => document.getElementById(id);
  const all = Object.keys(model.rows);
  const verdictNames = {
    pass: "成立",
    fail: "不成立",
    unknown: "未確定",
    not_applicable: "適用外",
    missing: "記録なし",
  };
  const familyNames = { electron: "電子", ion: "イオン", neutral: "中性", surface: "表面" };
  const layerNames = {
    conservation: "元素・電荷保存",
    consistency: "式と過程の整合",
    state: "参加状態",
    identity: "状態の同定",
    electron_binding: "電子束縛",
    standard_enthalpy: "標準反応エンタルピー",
    standard_gibbs: "標準反応ギブズエネルギー",
    penning_collision: "ペニング電離条件",
    thermochemistry: "共通参照の反応エンタルピー",
    energy: "重心系入射エネルギーの許容域",
    energy_relation: "過程別エネルギー関係",
    collision: "指定入射条件",
    collision_comparison: "衝突条件の根拠比較",
    rate_coefficient: "速度係数",
    cross_section: "断面積",
    reaction_evidence: "反応資料",
  };
  const disposition = {
    delivered: "採用",
    excluded: "除外",
    pending: "保留",
    alternative: "代替",
    superseded: "置換",
    outside_requested_scope: "要求外",
  };
  const normalize = (value) => String(value).normalize("NFKC").toLowerCase().replace(/\s+/g, "");
  const searchText = Object.fromEntries(
    all.map((id) => {
      const r = model.rows[id];
      const states = [...r.left, ...r.right].map(([state]) => state);
      return [
        id,
        normalize(
          [
            id,
            r.number,
            r.equation,
            r.family,
            r.process,
            r.process.replaceAll("_", " "),
            ...states,
          ].join(" "),
        ),
      ];
    }),
  );
  const urls = new Map();
  let selection,
    options,
    route,
    pages = [],
    page = 0,
    generation = 0,
    vizLoading;

  function textNode(tag, value, className) {
    const element = document.createElement(tag);
    element.textContent = value;
    if (className) element.className = className;
    return element;
  }
  function option(id, label, value) {
    $(id).add(new Option(label, value));
  }
  function optGroup(label, values) {
    const group = document.createElement("optgroup");
    group.label = label;
    for (const [id, title] of values) group.append(new Option(title, id));
    $("scope").append(group);
  }
  function prepareControls() {
    document.title = model.name + " · Reaction figures";
    $("title").textContent = model.name + " reaction pathways";
    const scopes = [["candidates", "全候補"]];
    if (model.delivered !== null) scopes.unshift(["delivered", "採用枝"]);
    if (model.initial.filtered) scopes.unshift(["initial", "指定した抽出条件"]);
    optGroup("反応集合", scopes);
    optGroup(
      "独立判定",
      model.layers.map((k) => ["layer:" + k, layerNames[k] || k]),
    );
    if (model.gates.length)
      optGroup(
        "採用条件の累積",
        model.gates.map(({ proposition, verdict }, i) => [
          "gate:" + i,
          i + 1 + "　" + proposition + " = " + verdict,
        ]),
      );
    for (const f of [...new Set(all.map((id) => model.rows[id].family))].sort())
      option("family", familyNames[f] || f, f);
    for (const p of [...new Set(all.flatMap((id) => model.rows[id].processScope))].sort())
      option("process", p.replaceAll("_", " "), p);
    for (const d of [...new Set(all.map((id) => model.rows[id].depth))].sort((a, b) => a - b))
      option("depth", String(d), d);
    for (const field of ["start", "via", "target"]) {
      option(field, field === "start" ? "供給状態" : field === "via" ? "指定なし" : "全経路", "");
      for (const [id, label] of Object.entries(model.path.states))
        option(field, label + "　(" + id + ")", id);
    }
    $("conditions").textContent = JSON.stringify(model.conditions, null, 2);
    $("exploration").textContent = model.exploration;
  }
  function reset() {
    const initial = model.initial;
    $("scope").value = initial.filtered ? "initial" : initial.scope;
    $("family").value = "";
    $("process").value = "";
    $("depth").value = "";
    $("search").value = "";
    $("start").value = initial.start_state || "";
    $("via").value = initial.via_state || "";
    $("target").value = initial.target || "";
    $("verdict").value = "pass";
    $("mode").value = "state-network";
    $("color").value = "family";
    $("population").value = "all";
    select(initial.terminal_reaction || "");
  }
  function scopedIds(key) {
    if (key === "initial") return model.initial.ids;
    if (key === "delivered") return model.delivered;
    if (key.startsWith("layer:")) {
      const group = key.slice(6),
        result = $("verdict").value;
      return all.filter((id) => (model.rows[id].assessments[group]?.verdict || "missing") === result);
    }
    if (key.startsWith("gate:")) {
      const gates = model.gates.slice(0, Number(key.slice(5)) + 1);
      return all.filter((id) => {
        const row = model.rows[id];
        if (row.disposition === "outside_requested_scope") return false;
        return gates.every(({ group, proposition, verdict }) => {
          const claim = row.assessments[group];
          return claim?.proposition === proposition && claim.verdict === verdict;
        });
      });
    }
    return all;
  }
  function filtered() {
    const scope = $("scope").value,
      family = $("family").value,
      depth = $("depth").value,
      search = normalize($("search").value);
    $("verdict-label").hidden = !scope.startsWith("layer:");
    return scopedIds(scope).filter((id) => {
      const row = model.rows[id];
      const process = $("process").value;
      return (
        (!family || row.family === family) &&
        (!process || row.processScope.includes(process)) &&
        (!depth || row.depth === Number(depth)) &&
        (!search || searchText[id].includes(search))
      );
    });
  }
  function terminalChoices(ids, target, previous) {
    $("terminal-label").hidden = !target;
    $("terminal").replaceChildren(new Option("すべて", ""));
    if (!target) return;
    for (const id of ids) {
      const row = model.rows[id];
      if (row.produces.includes(target)) option("terminal", row.number + "　" + row.equation, id);
    }
    const selected = model.rows[previous];
    if (selected?.produces.includes(target) && !ids.includes(previous))
      option("terminal", selected.number + "　" + selected.equation + "（選択範囲外）", previous);
    $("terminal").value = previous;
    if ($("terminal").selectedIndex < 0) $("terminal").value = "";
  }
  function chosenOptions() {
    const scope = $("scope").value;
    const result = { scope, color: $("color").value };
    if (scope === "initial") {
      result.base_scope = model.initial.scope;
      for (const k of ["family", "process", "require", "require_available", "level_resolution"]) {
        if (model.initial[k] != null) result[k] = model.initial[k];
      }
    }
    if (scope.startsWith("layer:")) result.verdict = $("verdict").value;
    if (scope.startsWith("gate:")) result.gates = model.gates.slice(0, Number(scope.slice(5)) + 1);
    if ($("depth").value) result.depth = Number($("depth").value);
    if ($("family").value) result.family_filter = $("family").value;
    if ($("process").value) result.process_filter = $("process").value;
    if ($("search").value) result.search = $("search").value;
    if (model.initial.seeds != null) result.seeds = model.initial.seeds;
    for (const [key, field] of [
      ["start_state", "start"],
      ["via_state", "via"],
      ["target", "target"],
      ["terminal_reaction", "terminal"],
    ]) {
      if ($(field).value) result[key] = $(field).value;
    }
    return result;
  }
  function select(previousTerminal = $("terminal").value) {
    const ids = filtered();
    terminalChoices(ids, $("target").value, previousTerminal);
    options = chosenOptions();
    if ((options.start_state || options.via_state) && !options.target) {
      route = { ids: [], steps: null, status: "invalid", reason: "経路の終点を選択してください。" };
    } else {
      try {
        route = queryPath(model, ids, options);
      } catch (error) {
        route = { ids: [], steps: null, status: "invalid", reason: error.message };
      }
    }
    selection = route.ids;
    pages = FigureRenderer.partition(model, selection).map((ids) => ({ ids }));
    if (pages.length > 1 && $("mode").value === "state-network")
      pages.unshift({ overview: true, ids: selection });
    page = 0;
    $("page").replaceChildren(
      ...pages.map((p, i) => {
        const row = model.rows[p.ids[0]];
        const name =
          p.overview || pages.length === 1
            ? "全体"
            : "深さ " + row.depth + "　" + (familyNames[row.family] || row.family);
        return new Option(i + 1 + " / " + pages.length + "　" + name + "　" + p.ids.length + "枝", i);
      }),
    );
    draw();
  }
  function status() {
    const count = selection.length;
    const summary =
      route.reason ||
      "該当 " + count.toLocaleString() + " 枝" + (route.depth != null ? "　最小深さ " + route.depth : "");
    $("status").replaceChildren(textNode("strong", summary));
    if (route.supportIds?.length || route.unresolvedIds?.length)
      $("status").append(
        textNode(
          "p",
          "供給支持 " + route.supportIds.length + " 枝　未確定を含む " + route.unresolvedIds.length + " 枝",
        ),
      );
    const details = {};
    if (Object.keys(route.blocked || {}).length) details.blocked_producers = route.blocked;
    if (Object.keys(route.excludedSeeds || {}).length) details.excluded_supplies = route.excludedSeeds;
    if (options.seeds) details.effective_supplies = route.effectiveSeeds;
    if (Object.keys(details).length) {
      const disclosure = document.createElement("details");
      disclosure.className = "why";
      disclosure.append(
        textNode("summary", "供給・未到達理由"),
        textNode("pre", JSON.stringify(details, null, 2)),
      );
      $("status").append(disclosure);
    }
  }
  function verdictText(key, claim) {
    if (key === "energy" && claim?.verdict === "fail") return "許容域なし";
    if (key === "energy" && claim?.verdict === "pass") {
      const constraint = claim.energy_constraint;
      if (constraint && constraint.endpoint_lower_eV === constraint.endpoint_upper_eV &&
          constraint.endpoint_lower_eV >= 0) {
        const sign = constraint.operator === ">=" ? "≥" : constraint.operator;
        return "E_COM " + sign + " " + constraint.endpoint_lower_eV + " eV";
      }
      return "許容域あり";
    }
    return verdictNames[claim?.verdict || "missing"];
  }
  function rows(ids, total = selection.length) {
    const scope = $("scope").value;
    const key = scope.startsWith("layer:") ? scope.slice(6)
      : scope.startsWith("gate:") ? model.gates[Number(scope.slice(5))].group
      : model.layers.includes("energy") ? "energy" : "conservation";
    $("verdict-column").textContent = layerNames[key] || key;
    $("record-count").textContent =
      "反応表　" + ids.length.toLocaleString() + " / " + total.toLocaleString() + " 枝";
    const fragment = document.createDocumentFragment();
    for (const id of ids) {
      const r = model.rows[id],
        tr = document.createElement("tr");
      tr.dataset.id = id;
      const first = document.createElement("td"),
        button = textNode("button", r.number + "　" + r.equation, "row");
      button.type = "button";
      first.append(button);
      tr.append(first);
      for (const value of [
        r.process.replaceAll("_", " "),
        r.depth,
        verdictText(key, r.assessments[key]),
        disposition[r.disposition] || r.disposition,
      ])
        tr.append(textNode("td", value));
      fragment.append(tr);
    }
    $("rows").replaceChildren(fragment);
    $("detail").replaceChildren();
  }
  function highlight(ids) {
    const active = new Set(ids),
      supports = new Set(route.supportIds || []);
    for (const g of document.querySelectorAll(".canvas [data-rids]")) {
      const match = g.dataset.rids.split(/\s+/).some((id) => active.has(id));
      g.classList.toggle("selected-edge", match);
      g.classList.toggle("muted-edge", active.size > 0 && !match);
    }
    for (const row of $("rows").rows) row.classList.toggle("selected-row", active.has(row.dataset.id));
    if (ids.length > 1) {
      $("detail").replaceChildren(
        textNode("p", ids.length + " 枝が対応します。反応式を選ぶと個別の判定根拠を表示します。"),
      );
      return;
    }
    const entries = [];
    for (const id of ids) {
      const row = model.rows[id];
      if (!row) continue;
      const prefix = supports.has(id) ? "供給支持　" : "";
      entries.push(textNode("strong", prefix + row.equation + " · " + row.process + " · " + id));
      const reasons = document.createElement("ul");
      for (const [key, claim] of Object.entries(row.assessments)) {
        reasons.append(
          textNode(
            "li",
            (layerNames[key] || key) +
              "　" +
              verdictText(key, claim) +
              "　" +
              claim.message,
          ),
        );
      }
      entries.push(reasons);
      const evidence = {};
      for (const key of ["unresolved", "unexpanded", "excluded"]) {
        if (model.path[key][id]) evidence[key] = model.path[key][id];
      }
      for (const [state] of [...row.left, ...row.right]) {
        const claims = model.path.stateClaims[state];
        if (claims) (evidence.participants ??= {})[state] = claims;
      }
      if (row.stabilization) evidence.stabilization = row.stabilization;
      if (Object.keys(evidence).length) {
        const d = document.createElement("details");
        d.append(
          textNode("summary", "経路判定・参加状態の根拠"),
          textNode("pre", JSON.stringify(evidence, null, 2)),
        );
        entries.push(d);
      }
    }
    $("detail").replaceChildren(...entries);
  }
  function destroyUrl(slot) {
    if (urls.has(slot)) URL.revokeObjectURL(urls.get(slot));
    urls.delete(slot);
    $(slot + "-svg").hidden = true;
    $(slot + "-png").hidden = true;
  }
  function display(slot, kind, result) {
    destroyUrl(slot);
    $(slot).replaceChildren();
    const notes = $(slot + "-notes");
    if (notes) notes.replaceChildren();
    if (notes && Object.keys(result.omissions || {}).length) {
      const d = document.createElement("details");
      d.className = "why";
      d.append(textNode("summary", "描画範囲 " + result.mapped + " / " + result.total));
      for (const [reason, n] of Object.entries(result.omissions))
        d.append(textNode("p", reason + " · " + n));
      notes.append(d);
    }
    if (!result.svg) {
      $(slot).append(textNode("p", result.reason || "描画可能な対象はありません。"));
      return;
    }
    const svg = new DOMParser().parseFromString(result.svg, "image/svg+xml").documentElement;
    if (svg.localName !== "svg") throw Error("SVG を読み込めません。");
    for (const g of svg.querySelectorAll('g[id^="channel--"]'))
      g.dataset.rids = g.id.split("--").slice(2).join(" ");
    $(slot).append(svg);
    const link = $(slot + "-svg"),
      url = URL.createObjectURL(new Blob([result.svg], { type: "image/svg+xml" }));
    urls.set(slot, url);
    link.href = url;
    link.download = kind + ".svg";
    link.hidden = false;
    $(slot + "-png").hidden = false;
    $(slot + "-png").onclick = () => downloadPng(slot, kind);
  }
  function downloadPng(slot, kind) {
    const img = new Image();
    img.onload = () => {
      const canvas = document.createElement("canvas");
      canvas.width = Math.ceil(img.naturalWidth * 2);
      canvas.height = Math.ceil(img.naturalHeight * 2);
      const ctx = canvas.getContext("2d");
      ctx.fillStyle = "white";
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
      canvas.toBlob((blob) => {
        if (!blob) {
          $("status").textContent = "PNG を生成できません。";
          return;
        }
        const url = URL.createObjectURL(blob),
          a = document.createElement("a");
        a.href = url;
        a.download = kind + ".png";
        a.click();
        setTimeout(() => URL.revokeObjectURL(url), 30000);
      }, "image/png");
    };
    img.onerror = () => {
      $("status").textContent = "PNG 用の SVG を読み込めません。";
    };
    img.src = urls.get(slot);
  }
  async function loadViz() {
    if (globalThis.Viz) return;
    if (!vizLoading)
      vizLoading = new Promise((resolve, reject) => {
        const script = document.createElement("script");
        script.src = "assets/viz.js";
        script.onload = resolve;
        script.onerror = () => reject(Error("Graphviz 資産を読み込めません。"));
        document.head.append(script);
      });
    await vizLoading;
  }
  function tab() {
    const value = location.hash.slice(1);
    return ["levels", "outcomes"].includes(value) ? value : "pathways";
  }
  async function draw() {
    const ticket = ++generation,
      active = tab();
    for (const id of ["pathways", "levels", "outcomes"]) $(id).hidden = id !== active;
    for (const link of document.querySelectorAll("nav a")) {
      if (link.hash === "#" + active) link.setAttribute("aria-current", "page");
      else link.removeAttribute("aria-current");
    }
    const ids = pages[page]?.ids || [];
    status();
    $("page").value = String(page);
    $("page").disabled = pages.length <= 1;
    $("previous").disabled = page <= 0;
    $("next").disabled = page + 1 >= pages.length;
    const render = async (
      slot,
      kind,
      shown,
      settings = options,
      context = route,
      total = selection.length,
    ) => {
      destroyUrl(slot);
      $(slot).replaceChildren();
      if (kind.endsWith("-network") && shown.length) await loadViz();
      if (ticket !== generation) return;
      const result = await FigureRenderer.figure(kind, model, shown, settings, context, total);
      if (ticket === generation) display(slot, kind, result);
    };
    try {
      if (active === "levels") {
        rows(selection);
        await render("levels-plot", "level-diagram", selection);
      } else if (active === "outcomes") {
        if ($("population").value === "all") {
          rows(all, all.length);
          await render(
            "outcomes-plot",
            "screening-outcomes",
            all,
            { scope: "candidates" },
            { status: "all", steps: null },
            all.length,
          );
        } else {
          rows(selection);
          await render("outcomes-plot", "screening-outcomes", selection);
        }
      } else {
        rows(ids);
        let sheet = options;
        if (pages.length > 1 && !pages[page]?.overview) {
          const offset = pages[0].overview ? 1 : 0;
          sheet = { ...options, sheet: page + 1 - offset, sheets: pages.length - offset };
        }
        await Promise.all([
          render("net", $("mode").value, ids, sheet),
          render("energy", "energy-profile", ids, sheet),
        ]);
      }
    } catch (error) {
      if (ticket === generation) $("status").append(textNode("p", "表示エラー　" + error.message));
    }
  }
  for (const id of [
    "scope",
    "verdict",
    "family",
    "process",
    "depth",
    "start",
    "via",
    "target",
    "color",
    "mode",
  ])
    $(id).addEventListener("change", () => select());
  $("terminal").onchange = () => select($("terminal").value);
  $("search").oninput = () => select();
  $("page").onchange = () => {
    page = Number($("page").value);
    draw();
  };
  $("previous").onclick = () => {
    page--;
    draw();
  };
  $("next").onclick = () => {
    page++;
    draw();
  };
  $("population").onchange = draw;
  $("reset").onclick = reset;
  $("rows").onclick = (e) => {
    const tr = e.target.closest("tr");
    if (tr) highlight([tr.dataset.id]);
  };
  for (const id of ["net", "energy", "levels-plot", "outcomes-plot"])
    $(id).onclick = (e) => {
      const g = e.target.closest("[data-rids]");
      if (!g) return;
      const ids = g.dataset.rids.split(/\s+/);
      if (["levels-plot", "outcomes-plot"].includes(id)) {
        rows(
          ids,
          id === "outcomes-plot" && $("population").value === "all" ? all.length : selection.length,
        );
        $("records").open = true;
      }
      highlight(ids);
    };
  addEventListener("hashchange", draw);
  prepareControls();
  reset();
})();
