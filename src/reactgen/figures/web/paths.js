/* Query a saved reaction hypergraph. Reachability counts available state species, not particles. */
(() => {
  "use strict";

  class PathSelectionError extends Error {}

  function validate(model, ids, options) {
    const { path, rows } = model;
    for (const id of ids) {
      if (!Object.hasOwn(rows, id)) throw Error("Unknown saved reaction: " + id);
    }
    const seeds = options.seeds ?? path.seeds;
    for (const state of [...seeds, options.start_state, options.via_state, options.target]) {
      if (state && !Object.hasOwn(path.states, state)) {
        throw new PathSelectionError("Unknown saved pathway state: " + state + ". " + model.exploration);
      }
    }
    if (
      (options.start_state || options.via_state || options.terminal_reaction) &&
      !options.target
    ) {
      throw new PathSelectionError("A start, via state or terminal reaction requires a target.");
    }
    if (options.via_state && [options.start_state, options.target].includes(options.via_state)) {
      throw new PathSelectionError("The via state must differ from both endpoints.");
    }
    if (options.terminal_reaction) {
      const edge = rows[options.terminal_reaction];
      if (!edge) throw new PathSelectionError("Unknown saved terminal reaction: " + options.terminal_reaction);
      if (!edge.produces.includes(options.target))
        throw new PathSelectionError("The terminal reaction does not produce the target in net stoichiometry.");
    }
  }

  // Activate each edge only after its last required state first becomes available.
  // A positive net product can become a source at the next AND depth.
  function availability(rows, ids, seeds, withheld) {
    const layers = new Map(seeds.map((s) => [s, 0])),
      producers = new Map(),
      edgeSteps = new Map();
    const waiting = new Map(),
      consumers = new Map(),
      initial = [];
    for (const id of ids) {
      const inputs = rows[id].left;
      waiting.set(id, inputs.length);
      if (!inputs.length) initial.push(id);
      for (const [s] of inputs) {
        if (!consumers.has(s)) consumers.set(s, []);
        consumers.get(s).push(id);
      }
    }
    let frontier = [...seeds],
      depth = 0;
    while (frontier.length || (depth === 0 && initial.length)) {
      const activate = depth === 0 ? initial : [];
      for (const state of frontier) {
        for (const id of consumers.get(state) ?? []) {
          const n = waiting.get(id) - 1;
          waiting.set(id, n);
          if (!n) activate.push(id);
        }
      }
      const next = [];
      for (const id of activate) {
        edgeSteps.set(id, depth + 1);
        for (const state of rows[id].produces) {
          if (withheld && state === withheld) continue;
          if (!layers.has(state)) {
            layers.set(state, depth + 1);
            producers.set(state, []);
            next.push(state);
          }
          if (layers.get(state) === depth + 1) producers.get(state).push(id);
        }
      }
      frontier = next;
      depth++;
    }
    return { layers, producers, edgeSteps };
  }

  function recordStep(steps, occurrences, id, step) {
    if (steps[id] === undefined) {
      steps[id] = step;
    } else if (steps[id] !== step) {
      const positions = new Set(occurrences[id] ?? [steps[id]]);
      positions.add(step);
      occurrences[id] = [...positions].sort((a, b) => a - b);
      steps[id] = Math.min(steps[id], step);
    }
  }

  function dependencies(rows, available, stateList, steps, occurrences) {
    const ids = new Set(),
      seen = new Set(),
      pending = [...stateList];
    while (pending.length) {
      const state = pending.pop();
      if (seen.has(state)) continue;
      seen.add(state);
      for (const id of available.producers.get(state) ?? []) {
        ids.add(id);
        recordStep(steps, occurrences, id, available.edgeSteps.get(id));
        for (const [input] of rows[id].left) pending.push(input);
      }
    }
    return ids;
  }

  function blockedProducers(rows, ids, target, available, options, exclusions) {
    const output = {};
    for (const id of ids) {
      const edge = rows[id];
      if (
        (options.terminal_reaction && options.terminal_reaction !== id) ||
        !edge.produces.includes(target)
      )
        continue;
      if (exclusions[id]) output[id] = { excluded: exclusions[id] };
      else if (edge.depth === 0) output[id] = { inspectionOnly: true };
      else {
        const missing = edge.left.map(([s]) => s).filter((s) => !available.layers.has(s));
        if (missing.length) output[id] = { missing };
      }
    }
    return output;
  }

  // Keep the provenance of each state on a designated conversion chain separate from
  // ordinary supports. Cyclic or unchanged spectators cannot supply a via-state label.
  function traced(rows, eligible, available, options) {
    const start = options.start_state || options.via_state,
      target = options.target;
    const via = options.start_state ? options.via_state : null;
    if (!available.layers.has(start)) return null;
    const inputs = new Map();
    for (const id of eligible) {
      if (!available.edgeSteps.has(id) || rows[id].ambiguous) continue;
      for (const input of rows[id].consumes) {
        if (!inputs.has(input)) inputs.set(input, []);
        inputs.get(input).push(id);
      }
    }
    const dist = new Map(),
      previous = new Map();
    const key = (s, passed) => JSON.stringify([s, passed]);
    const origin = key(start, !via),
      // Reaching the designated terminal requires traversing its edge, even at a supplied target.
      goal = options.terminal_reaction
        ? JSON.stringify([target, true, options.terminal_reaction])
        : key(target, true);
    dist.set(origin, available.layers.get(start));
    let frontier = new Set([origin]);
    while (frontier.size) {
      const next = new Set();
      for (const vertex of frontier) {
        const [state, passed] = JSON.parse(vertex);
        if (vertex === goal) continue;
        for (const id of inputs.get(state) ?? []) {
          const edge = rows[id];
          const step = Math.max(dist.get(vertex) + 1, available.edgeSteps.get(id));
          for (const product of edge.produces) {
            if (
              product === target &&
              (!passed || (options.terminal_reaction && options.terminal_reaction !== id))
            )
              continue;
            const dest = product === target ? goal : key(product, passed || product === via);
            const old = dist.get(dest) ?? Infinity;
            if (step > old) continue;
            if (step < old) {
              dist.set(dest, step);
              previous.set(dest, new Map());
              next.add(dest);
            }
            if (previous.has(dest))
              previous.get(dest).set(JSON.stringify([vertex, id]), [vertex, id]);
          }
        }
      }
      frontier = next;
    }
    if (!dist.has(goal)) return null;
    const steps = {},
      occurrences = {},
      main = new Set(),
      others = new Set([start]),
      seen = new Set(),
      stack = [goal];
    while (stack.length) {
      const k = stack.pop();
      if (seen.has(k)) continue;
      seen.add(k);
      for (const [parent, id] of (previous.get(k) ?? new Map()).values()) {
        main.add(id);
        recordStep(steps, occurrences, id, dist.get(k));
        const [from] = JSON.parse(parent);
        for (const [input] of rows[id].left) if (input !== from) others.add(input);
        stack.push(parent);
      }
    }
    return {
      main,
      support: dependencies(rows, available, others, steps, occurrences),
      steps,
      occurrences,
      depth: dist.get(goal)
    };
  }

  function targetSupports(rows, eligible, available, options) {
    if (options.start_state || options.via_state) return traced(rows, eligible, available, options);
    const main = new Set();
    let depth = Infinity;
    for (const id of eligible) {
      if (
        !rows[id].produces.includes(options.target) ||
        (options.terminal_reaction && options.terminal_reaction !== id)
      )
        continue;
      const step = available.edgeSteps.get(id);
      if (step === undefined || step > depth) continue;
      if (step < depth) main.clear();
      depth = step;
      main.add(id);
    }
    if (!main.size) return null;
    const steps = Object.fromEntries([...main].map((id) => [id, depth]));
    const inputs = Array.from(main).flatMap((id) => rows[id].left.map(([s]) => s));
    const occurrences = {};
    return {
      main,
      support: dependencies(rows, available, inputs, steps, occurrences),
      steps,
      occurrences,
      depth
    };
  }

  globalThis.queryPath = function queryPath(model, reactionIds, options = {}) {
    const { path, rows } = model,
      selected = [...new Set(reactionIds)];
    validate(model, selected, options);
    const excluded = path.excluded;
    const excludedSeeds = path.refutedSeeds;
    const seeds = [...new Set(options.seeds ?? path.seeds)],
      effective = seeds.filter((s) => !excludedSeeds[s]);
    const result = {
      ids: [],
      steps: null,
      depth: null,
      supportIds: [],
      unresolvedIds: [],
      reason: "",
      status: "all",
      blocked: {},
      effectiveSeeds: effective,
      excludedSeeds: Object.fromEntries(
        seeds.filter((s) => excludedSeeds[s]).map((s) => [s, excludedSeeds[s]])
      )
    };
    if (!options.target && options.seeds == null)
      return { ...result, ids: selected };
    const eligible = selected.filter((id) => !excluded[id] && rows[id].depth > 0);
    const target = options.target;
    // A return path begins at its explicitly named origin. Availability still requires
    // an actual supply or an independent producer before that origin can seed the trace.
    const withheld = options.start_state === target ? null : target;
    const source = withheld ? effective.filter((s) => s !== withheld) : effective;
    if (
      target &&
      effective.includes(target) &&
      (!options.start_state || options.start_state === target) &&
      !options.terminal_reaction &&
      !options.via_state
    ) {
      return { ...result, status: "supplied", depth: 0, steps: {}, reason: "Target is supplied." };
    }
    result.effectiveSeeds = source;
    const available = availability(rows, eligible, source, withheld);
    const uncertain = (ids) =>
      ids.filter(
        (id) =>
          path.unresolved[id]?.length ||
          [...rows[id].left, ...rows[id].right].some(
            ([s]) => path.stateClaims[s]
          )
      );
    if (!target) {
      const ids = [...available.edgeSteps.keys()];
      return {
        ...result,
        ids,
        steps: Object.fromEntries(available.edgeSteps),
        unresolvedIds: uncertain(ids)
      };
    }
    result.blocked = blockedProducers(rows, selected, target, available, options, excluded);
    if (options.terminal_reaction && !selected.includes(options.terminal_reaction)) {
      return {
        ...result,
        status: "unreachable",
        reason: "Terminal reaction is outside the selected set."
      };
    }
    for (const [role, state] of [
      ["Start", options.start_state],
      ["Via", options.via_state]
    ]) {
      if (state && !available.layers.has(state)) {
        return {
          ...result,
          status: "unreachable",
          reason: role + " state has no independent supply in this selection."
        };
      }
    }
    const found = targetSupports(rows, eligible, available, options);
    if (!found) {
      const canProduce = eligible.some(
        (id) =>
          rows[id].produces.includes(target) &&
          available.edgeSteps.has(id) &&
          (!options.terminal_reaction || options.terminal_reaction === id)
      );
      const reason = canProduce
        ? "The available channels do not trace the specified state conversion."
        : "No independently supported producer of the target in the selected channels.";
      return { ...result, status: "unreachable", reason };
    }
    const { main, support, steps, occurrences, depth } = found;
    for (const id of main) support.delete(id);
    const ids = [...main, ...support].sort((a, b) => steps[a] - steps[b] || a.localeCompare(b));
    return {
      ...result,
      status: "found",
      ids,
      steps,
      occurrences,
      depth,
      supportIds: [...support],
      unresolvedIds: uncertain(ids)
    };
  };
  globalThis.queryPath.SelectionError = PathSelectionError;
})();
