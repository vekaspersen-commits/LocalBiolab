/* LocalBiolab Interactive Showcase */

document.addEventListener("DOMContentLoaded", () => {
  initMobileNav();
  initHeroInspector();
  initTourTabs();
  initDraggableWorkbench();
  initToolInspector();
  initResultsSwitcher();
  initFastaViewer();
  initResultsPngViewer();
  initResultsGbViewer();
  initFlagships();
  initToolCatalog();
  initLightbox();
  initCopyButtons();
  initLatestReleaseDownload();
});

/* --------------------------------------------------------------------------
   Mobile Navigation
   -------------------------------------------------------------------------- */
function initMobileNav() {
  const header = document.querySelector(".site-header");
  const toggle = document.getElementById("nav-toggle");
  if (!header || !toggle) return;

  toggle.addEventListener("click", () => {
    const open = header.classList.toggle("nav-open");
    toggle.setAttribute("aria-expanded", String(open));
  });

  header.querySelectorAll(".nav-links a").forEach((link) => {
    link.addEventListener("click", () => {
      header.classList.remove("nav-open");
      toggle.setAttribute("aria-expanded", "false");
    });
  });
}

/* --------------------------------------------------------------------------
   Hero Interactive Node Inspector
   -------------------------------------------------------------------------- */
function initHeroInspector() {
  const details = {
    fetch: {
      name: "rcsb-pdb-fetch (Online)",
      detail: "Downloads PDB 1LYZ from RCSB into a typed structure.pdb output socket."
    },
    relax: {
      name: "openmm-relax (Pixi CUDA/CPU)",
      detail: "Relieves steric clashes via implicit-solvent energy minimization in its own Pixi env."
    },
    ddg: {
      name: "thermompnn [PAUSE breakpoint]",
      detail: "Scans 820 point mutations while masking 98 conserved/coevolving residues; pauses for review."
    },
    clone: {
      name: "plasmid-assemble (Gibson)",
      detail: "Assembles the codon-optimized insert into a T7 expression vector (.gbk) ready for QC."
    }
  };

  const nodes = document.querySelectorAll("[data-hero-node]");
  const nameEl = document.getElementById("hero-node-name");
  const detailEl = document.getElementById("hero-node-detail");

  nodes.forEach((btn) => {
    btn.addEventListener("click", () => {
      nodes.forEach((n) => n.classList.remove("is-selected"));
      btn.classList.add("is-selected");
      const key = btn.dataset.heroNode;
      if (details[key]) {
        nameEl.textContent = details[key].name;
        detailEl.textContent = details[key].detail;
      }
    });
  });
}

/* --------------------------------------------------------------------------
   Inside the App: 3-Tab Tour & Topbar Sync
   -------------------------------------------------------------------------- */
let appMolViewer = null;
let appMolLoadedFile = null;
let appMolSpinning = false;
let appMolStyle = "cartoon";
let appMolColor = "chain";
let appMolShowLigands = true;
let appMolShowPocket = false;
let appMolCurrentFileKey = "vina";

function activateTourTab(targetId) {
  const tabs = document.querySelectorAll(".tour-tab");
  const panels = document.querySelectorAll(".tour-panel");
  tabs.forEach((t) => t.setAttribute("aria-selected", String(t.getAttribute("aria-controls") === targetId)));
  panels.forEach((p) => p.classList.toggle("is-active", p.id === targetId));

  const wbBtn = document.getElementById("topbar-mode-workbench");
  const resBtn = document.getElementById("topbar-mode-results");
  if (wbBtn && resBtn) {
    const isResults = targetId === "panel-results";
    wbBtn.classList.toggle("is-active", !isResults);
    resBtn.classList.toggle("is-active", isResults);
  }

  if (targetId === "panel-workbench") {
    requestAnimationFrame(drawWorkbenchWires);
  } else if (targetId === "panel-results") {
    const pdbSub = document.getElementById("results-view-pdb");
    if (pdbSub && pdbSub.classList.contains("is-active")) {
      ensureAppPdbViewer();
    }
  }
}

function initTourTabs() {
  document.querySelectorAll(".tour-tab").forEach((tab) => {
    tab.addEventListener("click", () => activateTourTab(tab.getAttribute("aria-controls")));
  });
  const wbBtn = document.getElementById("topbar-mode-workbench");
  const resBtn = document.getElementById("topbar-mode-results");
  if (wbBtn) wbBtn.addEventListener("click", () => activateTourTab("panel-workbench"));
  if (resBtn) resBtn.addEventListener("click", () => activateTourTab("panel-results"));
}

function initResultsSwitcher() {
  const items = document.querySelectorAll("[data-results-item]");
  const views = {
    fasta: document.getElementById("results-view-fasta"),
    pdb: document.getElementById("results-view-pdb"),
    png: document.getElementById("results-view-png"),
    gb: document.getElementById("results-view-gb")
  };
  if (!items.length || !views.fasta || !views.pdb) return;

  items.forEach((btn) => {
    btn.addEventListener("click", () => {
      const target = btn.dataset.resultsItem;
      items.forEach((b) => {
        const active = b === btn;
        b.classList.toggle("is-active", active);
        b.setAttribute("aria-selected", String(active));
      });
      Object.entries(views).forEach(([key, el]) => {
        if (el) el.classList.toggle("is-active", key === target);
      });
      if (target === "pdb") {
        ensureAppPdbViewer();
      }
    });
  });
}

/* --------------------------------------------------------------------------
   Tab 1: Authentic Drag-and-Drop Tools + Interactive Port Wiring Workbench
   -------------------------------------------------------------------------- */
const wbToolCatalog = {
  "rcsb-pdb-fetch": {
    title: "Fetch PDB Structure",
    sub: "Online RCSB · 1LYZ",
    inputs: [],
    outputs: [{ name: "pdb", label: "structure.pdb", type: "structure.pdb", cat: "str" }]
  },
  "pdbfixer-prep": {
    title: "PDBFixer Repair",
    sub: "Pixi env · pH 7.0",
    inputs: [{ name: "raw", label: "raw.pdb", type: "structure.pdb", cat: "str" }],
    outputs: [{ name: "fixed", label: "fixed.pdb", type: "structure.pdb", cat: "str" }]
  },
  "openmm-relax": {
    title: "OpenMM Relax",
    sub: "Pixi CUDA/CPU",
    inputs: [{ name: "pdb", label: "input.pdb", type: "structure.pdb", cat: "str" }],
    outputs: [{ name: "relaxed", label: "relaxed.pdb", type: "structure.pdb", cat: "str" }]
  },
  thermompnn: {
    title: "ThermoMPNN ddG",
    sub: "Pixi CUDA/CPU",
    inputs: [{ name: "pdb", label: "structure.pdb", type: "structure.pdb", cat: "str" }],
    outputs: [
      { name: "seq", label: "top_variant.fasta", type: "sequence.protein.fasta", cat: "seq" },
      { name: "ddg", label: "ddg_table.tsv", type: "table.tsv", cat: "tbl" }
    ]
  },
  "autodock-vina": {
    title: "AutoDock Vina",
    sub: "CPU multi-thread",
    inputs: [{ name: "receptor", label: "receptor.pdb", type: "structure.pdb", cat: "str" }],
    outputs: [
      { name: "pose", label: "best_pose.pdb", type: "structure.pdb", cat: "str" },
      { name: "scores", label: "scores.tsv", type: "table.tsv", cat: "tbl" }
    ]
  },
  "gromacs-md": {
    title: "GROMACS MD",
    sub: "Explicit water · CUDA",
    inputs: [{ name: "complex", label: "complex.pdb", type: "structure.pdb", cat: "str" }],
    outputs: [{ name: "traj", label: "trajectory.pdb", type: "structure.pdb", cat: "str" }]
  },
  "codon-optimize": {
    title: "Codon Optimize",
    sub: "E. coli K-12",
    inputs: [{ name: "aa", label: "protein.fasta", type: "sequence.protein.fasta", cat: "seq" }],
    outputs: [{ name: "cds", label: "optimized.fasta", type: "sequence.dna.fasta", cat: "seq" }]
  },
  "plasmid-assemble": {
    title: "Gibson Assembly",
    sub: "T7 Vector",
    inputs: [{ name: "insert", label: "insert.fasta", type: "sequence.dna.fasta", cat: "seq" }],
    outputs: [{ name: "gbk", label: "construct.gbk", type: "sequence.dna.fasta", cat: "seq" }]
  }
};

const wbPortColor = {
  seq: "#3B82F6",
  aln: "#14B8A6",
  str: "#F59E0B",
  tbl: "#94A3B8"
};

let wbNodes = [];
let wbEdges = [];
let wbNextId = 1;
let wbSelectedNodeId = null;

function resetWbStarterGraph() {
  wbNodes = [
    { id: "n1", toolId: "rcsb-pdb-fetch", x: 24, y: 74 },
    { id: "n2", toolId: "pdbfixer-prep", x: 286, y: 74 },
    { id: "n3", toolId: "autodock-vina", x: 548, y: 158 }
  ];
  wbEdges = [
    { id: "e1", fromNode: "n1", fromPort: "pdb", toNode: "n2", toPort: "raw", type: "structure.pdb", cat: "str" },
    { id: "e2", fromNode: "n2", fromPort: "fixed", toNode: "n3", toPort: "receptor", type: "structure.pdb", cat: "str" }
  ];
  wbNextId = 4;
  wbSelectedNodeId = "n3";
}

function wbWouldCreateCycle(fromNode, toNode) {
  if (fromNode === toNode) return true;
  const visited = new Set([toNode]);
  const stack = [toNode];
  while (stack.length) {
    const cur = stack.pop();
    if (cur === fromNode) return true;
    wbEdges.forEach((e) => {
      if (e.fromNode === cur && !visited.has(e.toNode)) {
        visited.add(e.toNode);
        stack.push(e.toNode);
      }
    });
  }
  return false;
}

function wbIsCompatible(outPort, targetNodeId, targetPort) {
  if (outPort.nodeId === targetNodeId) return { ok: false, reason: "Cannot connect a node to itself" };
  if (outPort.type !== targetPort.type) {
    return { ok: false, reason: `Type mismatch: ${outPort.type} cannot wire to ${targetPort.type}` };
  }
  if (wbWouldCreateCycle(outPort.nodeId, targetNodeId)) {
    return { ok: false, reason: "Cycle guard: connection would create a loop" };
  }
  return { ok: true, reason: "" };
}

function updateWbStatusBar() {
  const selEl = document.getElementById("wb-selected-readout");
  const statsEl = document.getElementById("wb-graph-stats");
  if (selEl) {
    const node = wbNodes.find((n) => n.id === wbSelectedNodeId);
    selEl.textContent = node ? node.toolId : "none";
  }
  if (statsEl) {
    statsEl.textContent = `${wbNodes.length} node${wbNodes.length === 1 ? "" : "s"} · ${wbEdges.length} wire${wbEdges.length === 1 ? "" : "s"}`;
  }
}

function renderWbNodes() {
  const layer = document.getElementById("wb-nodes-layer");
  const canvas = document.getElementById("wb-canvas");
  if (!layer || !canvas) return;

  layer.innerHTML = "";

  wbNodes.forEach((node) => {
    const spec = wbToolCatalog[node.toolId];
    if (!spec) return;

    const card = document.createElement("div");
    card.className = "wb-node";
    if (node.id === wbSelectedNodeId) card.classList.add("is-selected");
    card.dataset.wbId = node.id;
    card.style.left = `${node.x}px`;
    card.style.top = `${node.y}px`;

    const inputsHtml = spec.inputs
      .map((p) => {
        const connected = wbEdges.some((e) => e.toNode === node.id && e.toPort === p.name);
        return `
          <div class="wb-pin-item">
            <button type="button" class="wb-socket ${connected ? "is-connected" : ""}"
              data-socket-dir="in" data-node-id="${node.id}" data-port-name="${p.name}"
              data-port-type="${p.type}" data-port-cat="${p.cat}"
              title="Input: ${escapeHtml(p.label)} (${escapeHtml(p.type)})"
              aria-label="Input ${escapeHtml(p.label)}"></button>
            <span>${escapeHtml(p.label)}</span>
          </div>`;
      })
      .join("");

    const outputsHtml = spec.outputs
      .map((p) => {
        const connected = wbEdges.some((e) => e.fromNode === node.id && e.fromPort === p.name);
        return `
          <div class="wb-pin-item">
            <span>${escapeHtml(p.label)}</span>
            <button type="button" class="wb-socket ${connected ? "is-connected" : ""}"
              data-socket-dir="out" data-node-id="${node.id}" data-port-name="${p.name}"
              data-port-type="${p.type}" data-port-cat="${p.cat}"
              title="Output: ${escapeHtml(p.label)} (${escapeHtml(p.type)}) - drag to connect"
              aria-label="Output ${escapeHtml(p.label)}"></button>
          </div>`;
      })
      .join("");

    card.innerHTML = `
      <div class="wb-node-header">
        <span>${escapeHtml(spec.title)}</span>
        <span class="wb-node-actions">
          <button type="button" class="wb-del-btn" title="Delete node" aria-label="Delete ${escapeHtml(spec.title)}">×</button>
        </span>
      </div>
      <div class="wb-node-body">
        <span class="wb-node-meta">${escapeHtml(node.toolId)} · ${escapeHtml(spec.sub)}</span>
        <div class="wb-pins-row">
          <div class="wb-pin-col">${inputsHtml}</div>
          <div class="wb-pin-col is-right">${outputsHtml}</div>
        </div>
      </div>`;

    card.querySelector(".wb-del-btn").addEventListener("click", (e) => {
      e.stopPropagation();
      wbNodes = wbNodes.filter((n) => n.id !== node.id);
      wbEdges = wbEdges.filter((edge) => edge.fromNode !== node.id && edge.toNode !== node.id);
      if (wbSelectedNodeId === node.id) wbSelectedNodeId = wbNodes[0]?.id || null;
      renderWbNodes();
      drawWorkbenchWires();
    });

    let draggingNode = false;
    let ox = 0;
    let oy = 0;

    card.addEventListener("pointerdown", (e) => {
      wbSelectedNodeId = node.id;
      layer.querySelectorAll(".wb-node").forEach((el) => el.classList.toggle("is-selected", el.dataset.wbId === node.id));
      updateWbStatusBar();

      if (e.target.closest("button") || e.target.closest(".wb-socket")) return;
      draggingNode = true;
      card.setPointerCapture(e.pointerId);
      const r = card.getBoundingClientRect();
      ox = e.clientX - r.left;
      oy = e.clientY - r.top;
    });

    card.addEventListener("pointermove", (e) => {
      if (!draggingNode) return;
      const cRect = canvas.getBoundingClientRect();
      const maxX = Math.max(8, cRect.width - card.offsetWidth - 8);
      const maxY = Math.max(54, cRect.height - card.offsetHeight - 40);
      node.x = Math.round(Math.max(8, Math.min(maxX, e.clientX - cRect.left - ox)));
      node.y = Math.round(Math.max(52, Math.min(maxY, e.clientY - cRect.top - oy)));
      card.style.left = `${node.x}px`;
      card.style.top = `${node.y}px`;
      drawWorkbenchWires();
    });

    card.addEventListener("pointerup", (e) => {
      if (draggingNode) {
        draggingNode = false;
        if (card.hasPointerCapture(e.pointerId)) {
          card.releasePointerCapture(e.pointerId);
        }
      }
    });

    layer.appendChild(card);
  });

  bindSocketWiring();
  updateWbStatusBar();
}

function getSocketCenter(socketEl, canvasRect) {
  const r = socketEl.getBoundingClientRect();
  return {
    x: r.left - canvasRect.left + r.width / 2,
    y: r.top - canvasRect.top + r.height / 2
  };
}

function drawWorkbenchWires() {
  const canvas = document.getElementById("wb-canvas");
  const svg = document.getElementById("wb-svg");
  const tooltip = document.getElementById("wb-wire-tooltip");
  const cutBtn = document.getElementById("wb-wire-cut");
  if (!canvas || !svg) return;

  const rect = canvas.getBoundingClientRect();
  if (rect.width === 0 || rect.height === 0) return;
  svg.setAttribute("viewBox", `0 0 ${rect.width} ${rect.height}`);
  svg.innerHTML = "";
  if (cutBtn) cutBtn.style.display = "none";

  let hideTimer = null;

  wbEdges.forEach((edge) => {
    const srcSock = canvas.querySelector(`[data-socket-dir="out"][data-node-id="${edge.fromNode}"][data-port-name="${edge.fromPort}"]`);
    const dstSock = canvas.querySelector(`[data-socket-dir="in"][data-node-id="${edge.toNode}"][data-port-name="${edge.toPort}"]`);
    if (!srcSock || !dstSock) return;

    const p1 = getSocketCenter(srcSock, rect);
    const p2 = getSocketCenter(dstSock, rect);
    const dx = Math.max(46, Math.abs(p2.x - p1.x) * 0.48);
    const d = `M ${p1.x} ${p1.y} C ${p1.x + dx} ${p1.y}, ${p2.x - dx} ${p2.y}, ${p2.x} ${p2.y}`;
    const midX = (p1.x + p2.x) / 2;
    const midY = (p1.y + p2.y) / 2;

    const visible = document.createElementNS("http://www.w3.org/2000/svg", "path");
    visible.setAttribute("d", d);
    visible.setAttribute("stroke", wbPortColor[edge.cat] || "#F59E0B");
    visible.setAttribute("class", "wb-wire-path");

    const hit = document.createElementNS("http://www.w3.org/2000/svg", "path");
    hit.setAttribute("d", d);
    hit.setAttribute("class", "wb-wire-hit");

    const showControls = (ev) => {
      if (hideTimer) clearTimeout(hideTimer);
      if (tooltip) {
        tooltip.classList.remove("is-error");
        tooltip.textContent = `${edge.fromPort} -> ${edge.toPort} (${edge.type})`;
        tooltip.style.display = "block";
        positionTooltip(ev, canvas, tooltip);
      }
      if (cutBtn) {
        cutBtn.style.display = "inline-flex";
        cutBtn.style.left = `${midX}px`;
        cutBtn.style.top = `${midY}px`;
        cutBtn.onclick = (clickEv) => {
          clickEv.stopPropagation();
          wbEdges = wbEdges.filter((w) => w.id !== edge.id);
          if (tooltip) tooltip.style.display = "none";
          renderWbNodes();
          drawWorkbenchWires();
        };
      }
    };

    const scheduleHide = () => {
      hideTimer = setTimeout(() => {
        if (tooltip) tooltip.style.display = "none";
        if (cutBtn) cutBtn.style.display = "none";
      }, 220);
    };

    hit.addEventListener("mouseenter", showControls);
    hit.addEventListener("mousemove", (ev) => {
      if (tooltip) positionTooltip(ev, canvas, tooltip);
    });
    hit.addEventListener("mouseleave", scheduleHide);
    if (cutBtn) {
      cutBtn.addEventListener("mouseenter", () => { if (hideTimer) clearTimeout(hideTimer); });
      cutBtn.addEventListener("mouseleave", scheduleHide);
    }

    svg.appendChild(visible);
    svg.appendChild(hit);
  });
}

function bindSocketWiring() {
  const canvas = document.getElementById("wb-canvas");
  const dragSvg = document.getElementById("wb-svg-drag");
  const tooltip = document.getElementById("wb-wire-tooltip");
  if (!canvas || !dragSvg) return;

  const outSockets = canvas.querySelectorAll('[data-socket-dir="out"]');
  const inSockets = canvas.querySelectorAll('[data-socket-dir="in"]');

  outSockets.forEach((sock) => {
    sock.addEventListener("pointerdown", (e) => {
      e.stopPropagation();
      const cRect = canvas.getBoundingClientRect();
      dragSvg.setAttribute("viewBox", `0 0 ${cRect.width} ${cRect.height}`);

      const outPort = {
        nodeId: sock.dataset.nodeId,
        portName: sock.dataset.portName,
        type: sock.dataset.portType,
        cat: sock.dataset.portCat
      };
      const start = getSocketCenter(sock, cRect);

      inSockets.forEach((inEl) => {
        const check = wbIsCompatible(outPort, inEl.dataset.nodeId, { type: inEl.dataset.portType });
        inEl.classList.toggle("is-compatible", check.ok);
        inEl.classList.toggle("is-incompatible", !check.ok);
      });

      const onMove = (moveEv) => {
        const curX = moveEv.clientX - cRect.left;
        const curY = moveEv.clientY - cRect.top;
        const hoverEl = document.elementFromPoint(moveEv.clientX, moveEv.clientY)?.closest?.('[data-socket-dir="in"]');

        let color = wbPortColor[outPort.cat] || "#10B981";
        let dashed = false;
        let endX = curX;
        let endY = curY;

        if (hoverEl) {
          const check = wbIsCompatible(outPort, hoverEl.dataset.nodeId, { type: hoverEl.dataset.portType });
          const center = getSocketCenter(hoverEl, cRect);
          endX = center.x;
          endY = center.y;
          if (!check.ok) {
            color = "#F87171";
            dashed = true;
            if (tooltip) {
              tooltip.classList.add("is-error");
              tooltip.textContent = check.reason;
              tooltip.style.display = "block";
              positionTooltip(moveEv, canvas, tooltip);
            }
          } else if (tooltip) {
            tooltip.classList.remove("is-error");
            tooltip.textContent = `Snap: ${outPort.portName} -> ${hoverEl.dataset.portName}`;
            tooltip.style.display = "block";
            positionTooltip(moveEv, canvas, tooltip);
          }
        } else if (tooltip) {
          tooltip.style.display = "none";
        }

        const dx = Math.max(40, Math.abs(endX - start.x) * 0.45);
        const d = `M ${start.x} ${start.y} C ${start.x + dx} ${start.y}, ${endX - dx} ${endY}, ${endX} ${endY}`;
        dragSvg.innerHTML = `<path d="${d}" fill="none" stroke="${color}" stroke-width="2.6" ${dashed ? 'stroke-dasharray="6 4"' : ""}/>`;
      };

      const onUp = (upEv) => {
        window.removeEventListener("pointermove", onMove);
        window.removeEventListener("pointerup", onUp);
        dragSvg.innerHTML = "";
        if (tooltip) {
          tooltip.style.display = "none";
          tooltip.classList.remove("is-error");
        }
        inSockets.forEach((inEl) => {
          inEl.classList.remove("is-compatible", "is-incompatible");
        });

        const dropEl = document.elementFromPoint(upEv.clientX, upEv.clientY)?.closest?.('[data-socket-dir="in"]');
        if (dropEl) {
          const targetNodeId = dropEl.dataset.nodeId;
          const targetPortName = dropEl.dataset.portName;
          const targetType = dropEl.dataset.portType;
          const check = wbIsCompatible(outPort, targetNodeId, { type: targetType });
          if (check.ok) {
            wbEdges = wbEdges.filter((edge) => !(edge.toNode === targetNodeId && edge.toPort === targetPortName));
            wbEdges.push({
              id: `e${Date.now()}_${Math.random().toString(16).slice(2, 6)}`,
              fromNode: outPort.nodeId,
              fromPort: outPort.portName,
              toNode: targetNodeId,
              toPort: targetPortName,
              type: outPort.type,
              cat: outPort.cat
            });
            renderWbNodes();
            drawWorkbenchWires();
          }
        }
      };

      window.addEventListener("pointermove", onMove);
      window.addEventListener("pointerup", onUp);
    });
  });
}

function addWbToolNode(toolId, x, y) {
  const canvas = document.getElementById("wb-canvas");
  if (!canvas || !wbToolCatalog[toolId]) return;
  const cRect = canvas.getBoundingClientRect();
  const id = `n${wbNextId++}`;
  const posX = x !== undefined ? Math.max(12, Math.min(Math.max(12, cRect.width - 234), x)) : 40 + ((wbNodes.length * 46) % Math.max(120, cRect.width - 270));
  const posY = y !== undefined ? Math.max(54, Math.min(Math.max(54, cRect.height - 135), y)) : 70 + ((wbNodes.length * 44) % Math.max(100, cRect.height - 190));

  wbNodes.push({ id, toolId, x: Math.round(posX), y: Math.round(posY), paused: false });
  wbSelectedNodeId = id;
  renderWbNodes();
  drawWorkbenchWires();
}

function initDraggableWorkbench() {
  const railList = document.getElementById("wb-rail-list");
  const canvas = document.getElementById("wb-canvas");
  const tidyBtn = document.getElementById("wb-tidy-btn");
  const resetBtn = document.getElementById("wb-reset-btn");
  if (!railList || !canvas) return;

  railList.innerHTML = Object.entries(wbToolCatalog)
    .map(([id, spec]) => {
      const portSummary = spec.outputs.map((o) => o.type.split(".")[0]).join(", ");
      return `
        <div class="rail-tool-card" draggable="true" data-rail-tool="${id}">
          <div class="rail-tool-info">
            <strong>${escapeHtml(id)}</strong>
            <span>${escapeHtml(spec.sub)} · ${escapeHtml(portSummary)}</span>
          </div>
          <button type="button" class="rail-add-btn" data-add-tool="${id}" aria-label="Add ${escapeHtml(id)}">+</button>
        </div>`;
    })
    .join("");

  railList.querySelectorAll("[data-rail-tool]").forEach((card) => {
    card.addEventListener("dragstart", (e) => {
      e.dataTransfer.setData("text/plain", card.dataset.railTool);
      e.dataTransfer.effectAllowed = "copy";
    });
  });

  railList.querySelectorAll("[data-add-tool]").forEach((btn) => {
    btn.addEventListener("click", (e) => {
      e.stopPropagation();
      addWbToolNode(btn.dataset.addTool);
    });
  });

  canvas.addEventListener("dragover", (e) => {
    e.preventDefault();
    e.dataTransfer.dropEffect = "copy";
    canvas.classList.add("is-drop-target");
  });

  canvas.addEventListener("dragleave", () => {
    canvas.classList.remove("is-drop-target");
  });

  canvas.addEventListener("drop", (e) => {
    e.preventDefault();
    canvas.classList.remove("is-drop-target");
    const toolId = e.dataTransfer.getData("text/plain");
    if (!toolId || !wbToolCatalog[toolId]) return;
    const cRect = canvas.getBoundingClientRect();
    addWbToolNode(toolId, e.clientX - cRect.left - 110, e.clientY - cRect.top - 24);
  });

  if (tidyBtn) {
    tidyBtn.addEventListener("click", () => {
      wbNodes.forEach((n, idx) => {
        const col = idx % 3;
        const row = Math.floor(idx / 3);
        n.x = 24 + col * 260;
        n.y = 68 + row * 155;
      });
      renderWbNodes();
      drawWorkbenchWires();
    });
  }

  if (resetBtn) {
    resetBtn.addEventListener("click", () => {
      resetWbStarterGraph();
      renderWbNodes();
      drawWorkbenchWires();
    });
  }

  resetWbStarterGraph();
  renderWbNodes();
  window.addEventListener("resize", drawWorkbenchWires);
  requestAnimationFrame(drawWorkbenchWires);
}

function positionTooltip(event, container, tooltip) {
  const cRect = container.getBoundingClientRect();
  tooltip.style.left = `${Math.max(8, Math.min(cRect.width - 250, event.clientX - cRect.left + 12))}px`;
  tooltip.style.top = `${Math.max(10, event.clientY - cRect.top - 32)}px`;
}

/* --------------------------------------------------------------------------
   Tab 2: Authentic Right Inspector SidePanel
   -------------------------------------------------------------------------- */
const inspectorTools = {
  jackhmmer: {
    title: "jackhmmer Homology Search",
    summary: "Iteratively searches protein databases to find distant evolutionary homologs of a query sequence.",
    whenToUse: "Use when BLAST misses remote homologs or you want a family of related proteins ready for multiple sequence alignment.",
    citation: "Potter et al., Nucleic Acids Research 2018 (HMMER web server) · BSD-3-Clause",
    inputPort: "Query Protein Sequence (FASTA)",
    supportsOnline: true,
    onlineLabel: "Online (0 GB DB)",
    localLabel: "Local (300 GB DB)",
    defaultMode: "online",
    onlineNote: "Online EMBL-EBI HMMER API avoids downloading a ~300 GB local sequence database. Sequences are sent to EMBL-EBI.",
    localNote: "Runs local HMMER 3.4 inside ~/.local/share/localbiolab/envs/jackhmmer/ against local FASTA/DB.",
    primaryKey: "database",
    primaryLabel: "Target Protein Database",
    primaryOptions: ["uniprot", "swissprot", "refprot", "pdb", "rp75"],
    primaryDefault: "uniprot",
    primaryHelp: "Reference database to search in Online mode (avoids downloading ~300 GB locally).",
    numericKey: "evalue",
    numericLabel: "Reporting Sequence E-value (E)",
    numericDefault: 0.001,
    numericHelp: "Maximum sequence E-value to report a hit in E-value cut-off mode. Smaller values (e.g. 1e-5) are stricter.",
    threads: 8,
    pause: true
  },
  thermompnn: {
    title: "ThermoMPNN Stability (ddG)",
    summary: "Performs rapid site-saturation mutagenesis across a 3D protein chain to predict folding free-energy stability changes (ddG in kcal/mol).",
    whenToUse: "Use after fetching or predicting a 3D protein structure to identify stabilizing point mutations before site-directed mutagenesis.",
    citation: "Dieckhaus et al., PNAS 2024 (ThermoMPNN) · MIT",
    inputPort: "Input 3D Protein Structure (PDB)",
    supportsOnline: false,
    onlineLabel: "Online (N/A)",
    localLabel: "Local (1.2 GB env)",
    defaultMode: "local",
    onlineNote: "ThermoMPNN executes locally inside an isolated PyTorch Pixi environment.",
    localNote: "Isolated Pixi env auto-selects CUDA GPU when present, or falls back cleanly to multi-core CPU.",
    primaryKey: "device",
    primaryLabel: "Compute Device",
    primaryOptions: ["cuda", "auto", "cpu"],
    primaryDefault: "cuda",
    primaryHelp: "Use CUDA GPU if available ('auto'/'cuda') or force CPU inference.",
    numericKey: "stabilizing_cutoff",
    numericLabel: "Stabilizing ddG Cutoff (kcal/mol)",
    numericDefault: -0.5,
    numericHelp: "Threshold below which substitutions are flagged as stabilizing (ddG <= -0.5 kcal/mol).",
    threads: 8,
    pause: true
  },
  "autodock-vina": {
    title: "AutoDock Vina CPU Docking",
    summary: "Runs multi-threaded CPU molecular docking with AutoDock Vina 1.2 to predict ligand binding poses and affinities (kcal/mol).",
    whenToUse: "Use on any CPU laptop/workstation after Receptor & Ligand Prep to dock small molecules into protein pockets.",
    citation: "Eberhardt et al., J. Chem. Inf. Model. 2021 (AutoDock Vina 1.2) · Apache-2.0",
    inputPort: "Prepared Receptor (PDBQT)",
    supportsOnline: false,
    onlineLabel: "Online (N/A)",
    localLabel: "Local (180 MB env)",
    defaultMode: "local",
    onlineNote: "AutoDock Vina runs 100% locally with zero sequence or ligand upload.",
    localNote: "Runs locally via isolated Pixi env using your configured CPU thread limit.",
    primaryKey: "auto_box_if_no_grid",
    primaryLabel: "Auto-Size Whole Protein Box",
    primaryOptions: ["true", "false"],
    primaryDefault: "true",
    primaryHelp: "When no .maps.fld grid is wired, automatically centers and sizes the box to fit the receptor (+6 A).",
    numericKey: "exhaustiveness",
    numericLabel: "Search Exhaustiveness",
    numericDefault: 8,
    numericHelp: "Monte Carlo search thoroughness (8 is standard; 16-32 improves convergence for flexible ligands).",
    threads: 16,
    pause: true
  }
};

function initToolInspector() {
  const toolBtns = document.querySelectorAll("[data-inspector-tool]");
  const titleEl = document.getElementById("insp-title");
  const descEl = document.getElementById("insp-desc");
  const whenEl = document.getElementById("insp-when");
  const citeEl = document.getElementById("insp-citation");
  const portLabelEl = document.getElementById("insp-input-port-label");
  const modeBtns = document.querySelectorAll("[data-mode-btn]");
  const modeNote = document.getElementById("insp-mode-note");
  const primaryLabel = document.getElementById("insp-primary-label");
  const primaryVal = document.getElementById("insp-primary-val");
  const primarySelect = document.getElementById("insp-primary-select");
  const primaryHelp = document.getElementById("insp-primary-help");
  const threadsInput = document.getElementById("insp-threads");
  const threadsVal = document.getElementById("insp-threads-val");
  const numLabel = document.getElementById("insp-numeric-label");
  const numVal = document.getElementById("insp-numeric-val");
  const numInput = document.getElementById("insp-numeric");
  const numHelp = document.getElementById("insp-numeric-help");
  const yamlPreview = document.getElementById("insp-yaml-preview");
  const copyYamlBtn = document.getElementById("copy-yaml-btn");

  if (!titleEl || !primarySelect) return;

  let currentToolId = "jackhmmer";
  let currentMode = "online";

  function renderYaml() {
    const tool = inspectorTools[currentToolId];
    const pVal = primarySelect.value;
    const formattedPrimary = pVal === "true" || pVal === "false" ? pVal : `"${pVal}"`;
    const nVal = numInput.value || tool.numericDefault;
    const threads = threadsInput.value;

    yamlPreview.textContent =
`nodes:
  - id: ${currentToolId.replace("-", "_")}
    tool_id: ${currentToolId}
    execution_mode: ${currentMode}
    params:
      ${tool.primaryKey}: ${formattedPrimary}
      ${tool.numericKey}: ${nVal}
      threads: ${threads}`;
  }

  function loadTool(toolId) {
    currentToolId = toolId;
    const t = inspectorTools[toolId];
    currentMode = t.defaultMode;

    toolBtns.forEach((b) => b.classList.toggle("is-selected", b.dataset.inspectorTool === toolId));
    titleEl.textContent = t.title;
    descEl.textContent = t.summary;
    if (whenEl) whenEl.textContent = t.whenToUse;
    if (citeEl) citeEl.textContent = t.citation;
    if (portLabelEl) portLabelEl.textContent = t.inputPort;

    modeBtns.forEach((btn) => {
      const m = btn.dataset.modeBtn;
      btn.textContent = m === "online" ? t.onlineLabel : t.localLabel;
      btn.disabled = m === "online" && !t.supportsOnline;
      btn.style.opacity = btn.disabled ? "0.45" : "1";
      btn.classList.toggle("is-active", m === currentMode);
    });
    modeNote.textContent = currentMode === "online" ? t.onlineNote : t.localNote;

    primaryLabel.textContent = t.primaryLabel;
    primarySelect.innerHTML = t.primaryOptions.map((opt) => `<option value="${opt}">${opt}</option>`).join("");
    primarySelect.value = t.primaryDefault;
    primaryVal.textContent = t.primaryDefault;
    primaryHelp.textContent = t.primaryHelp;

    threadsInput.value = String(t.threads);
    threadsVal.textContent = `${t.threads} cores`;

    numLabel.textContent = t.numericLabel;
    numInput.value = String(t.numericDefault);
    numVal.textContent = String(t.numericDefault);
    numHelp.textContent = t.numericHelp;

    renderYaml();
  }

  toolBtns.forEach((btn) => btn.addEventListener("click", () => loadTool(btn.dataset.inspectorTool)));

  modeBtns.forEach((btn) => {
    btn.addEventListener("click", () => {
      if (btn.disabled) return;
      currentMode = btn.dataset.modeBtn;
      modeBtns.forEach((b) => b.classList.toggle("is-active", b === btn));
      const t = inspectorTools[currentToolId];
      modeNote.textContent = currentMode === "online" ? t.onlineNote : t.localNote;
      renderYaml();
    });
  });

  primarySelect.addEventListener("change", () => {
    primaryVal.textContent = primarySelect.value;
    renderYaml();
  });

  threadsInput.addEventListener("input", () => {
    threadsVal.textContent = `${threadsInput.value} cores`;
    renderYaml();
  });

  numInput.addEventListener("input", () => {
    numVal.textContent = numInput.value;
    renderYaml();
  });

  if (copyYamlBtn) {
    copyYamlBtn.addEventListener("click", () => copyText(yamlPreview.textContent, copyYamlBtn, "Copy YAML"));
  }

  loadTool("jackhmmer");
}

/* --------------------------------------------------------------------------
   Tab 3: Authentic Results FASTA Viewer (desktop/src/viewers.rs)
   -------------------------------------------------------------------------- */
const fallbackFasta = `>antifold_input rfantibody_best_complex_HT , score=1.8129, global_score=1.8129, regions=['CDR1', 'CDR2', 'CDR3'], model_name=AntiFold, seed=42
QVQLVESGGGLVQPGGSLRLSCAASGGGGGGGSLGWFRQAPGQGLEAVAAIGGGGGGTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAAGGGGGGGWGQGTLVTVS
>antifold_design_1 T=0.20, sample=1, score=0.4105, global_score=1.6207, seq_recovery=0.9508, mutations=12
QVQLVESGGGLVQPGGSLRLSCAASGGSFSGYSWGWSRQAPGQGLEAVAAIGGGGDSTAYAGSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAAGGGGGGDWGQGTLVTVS
>antifold_design_2 T=0.20, sample=2, score=0.4065, global_score=1.6201, seq_recovery=0.9426, mutations=14
QVQLVESGGGLVQPGGSLRLSCAASGGSFSFYSWGWSRQAPGQGLEAVAAIGGGGDSTAYAGSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAAGGGGGGYWGQGTLVTVS
>antifold_design_3 T=0.20, sample=3, score=0.4024, global_score=1.6195, seq_recovery=0.9426, mutations=14
QVQLVESGGGLVQPGGSLRLSCAASGGSFSFYSWGWFRQAPGQGLEAVAAIGGGGDSSAYAGSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAAGGGGGGYWGQGTLVTVS
>antifold_design_4 T=0.20, sample=4, score=0.3938, global_score=1.6183, seq_recovery=0.9549, mutations=11
QVQLVESGGGLVQPGGSLRLSCAASGGSFSGYSWGWFRQAPGQGLEAVAAIGGGGDSTAYAGSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAAGGGGGGYWGQGTLVTVS`;

function aaColor(ch, scheme, refCh) {
  const c = ch.toUpperCase();
  if (scheme === "vsref" && refCh && c === refCh.toUpperCase()) {
    return "#526373";
  }
  if (scheme === "hydro") {
    if ("AILMFWV".includes(c)) return "#F59E0B";
    if ("DEKR".includes(c)) return "#3B82F6";
    return "#14B8A6";
  }
  // ClustalX style palette
  if ("AILMFWV".includes(c)) return "#60A5FA";
  if ("KR".includes(c)) return "#F87171";
  if ("DE".includes(c)) return "#C084FC";
  if ("NQST".includes(c)) return "#34D399";
  if ("G".includes(c)) return "#FB923C";
  if ("P".includes(c)) return "#FACC15";
  if ("HY".includes(c)) return "#2DD4BF";
  return "#E2E8F0";
}

async function initFastaViewer() {
  const container = document.getElementById("fasta-viewer-list");
  const statsEl = document.getElementById("fasta-stats-pill");
  const findInput = document.getElementById("fasta-find-input");
  const findStatus = document.getElementById("fasta-find-status");
  const zoomInput = document.getElementById("fasta-zoom");
  const zoomVal = document.getElementById("fasta-zoom-val");
  if (!container) return;

  let rawText = fallbackFasta;
  try {
    const res = await fetch("assets/data/antifold_designs.fasta");
    if (res.ok) rawText = await res.text();
  } catch (_) {
    // Fallback for file:// viewing
  }

  const records = [];
  let current = null;
  rawText.split(/\r?\n/).forEach((line) => {
    const trimmed = line.trim();
    if (!trimmed) return;
    if (trimmed.startsWith(">")) {
      if (current) records.push(current);
      const parts = trimmed.slice(1).split(/\s+/);
      current = { id: parts[0], desc: parts.slice(1).join(" "), seq: "" };
    } else if (current) {
      current.seq += trimmed;
    }
  });
  if (current) records.push(current);

  let viewMode = "cards";
  let colorScheme = "clustal";
  let zoomPct = 100;
  let query = "";

  function renderFasta() {
    const q = query.trim();
    const qLower = q.toLowerCase();
    const isMotif = q.length >= 2 && /^[a-zA-Z]+$/.test(q);
    const refSeq = records[0]?.seq || "";

    if (statsEl && records.length) {
      statsEl.textContent = `${records.length} seqs · ${refSeq.length} res`;
    }

    const filtered = records
      .map((rec, idx) => {
        const motifIdx = isMotif ? rec.seq.toUpperCase().indexOf(q.toUpperCase()) : -1;
        const textMatch = !qLower || rec.id.toLowerCase().includes(qLower) || rec.desc.toLowerCase().includes(qLower);
        return { rec, idx, motifIdx, keep: !qLower || textMatch || motifIdx !== -1 || (colorScheme === "vsref" && idx === 0) };
      })
      .filter((item) => item.keep);

    if (findStatus) {
      if (!qLower) findStatus.textContent = "";
      else if (isMotif) {
        const hits = filtered.filter((f) => f.motifIdx !== -1).length;
        findStatus.textContent = `${hits} seq(s) match motif '${q.toUpperCase()}'`;
      } else {
        findStatus.textContent = `Showing ${filtered.length} of ${records.length} sequence(s)`;
      }
    }

    const fontSizePx = (12.8 * (zoomPct / 100)).toFixed(1);

    if (viewMode === "raw") {
      container.innerHTML = `<pre class="fasta-raw-pre" style="font-size:${fontSizePx}px">${escapeHtml(rawText)}</pre>`;
      return;
    }

    if (viewMode === "matrix") {
      const rowsHtml = filtered
        .map(({ rec }) => {
          const colored = Array.from(rec.seq)
            .map((ch, i) => `<span style="color:${aaColor(ch, colorScheme, refSeq[i])}">${escapeHtml(ch)}</span>`)
            .join("");
          return `<div class="fasta-matrix-row"><span class="fasta-matrix-name">${escapeHtml(rec.id)}</span><span>${colored}</span></div>`;
        })
        .join("");
      container.innerHTML = `<div class="fasta-matrix-wrap" style="font-size:${fontSizePx}px">${rowsHtml}</div>`;
      return;
    }

    // FASTA Cards (default, matching desktop/src/viewers.rs)
    container.innerHTML = "";
    if (!filtered.length) {
      container.innerHTML = `<p class="flag-help">No sequences match the current search filter.</p>`;
      return;
    }

    filtered.forEach(({ rec, idx, motifIdx }) => {
      const kda = (rec.seq.length * 0.11).toFixed(1);
      const card = document.createElement("div");
      card.className = "fasta-card";

      const head = document.createElement("div");
      head.className = "fasta-card-head";
      head.innerHTML = `
        <div class="fasta-card-id-wrap">
          <span class="fasta-idx-badge">#${idx + 1}</span>
          <span class="fasta-card-id">${escapeHtml(rec.id)}</span>
          <span class="fasta-card-desc">${escapeHtml(rec.desc)}</span>
        </div>
        <div class="fasta-card-actions">
          <button type="button" class="runs-mini-btn" style="cursor:pointer;">Copy FASTA</button>
          <span class="fasta-stat-pill">${rec.seq.length} aa · ~${kda} kDa</span>
        </div>`;

      const copyBtn = head.querySelector("button");
      copyBtn.addEventListener("click", () => copyText(`>${rec.id} ${rec.desc}\n${rec.seq}\n`, copyBtn, "Copy FASTA"));

      const well = document.createElement("div");
      well.className = "fasta-seq-well";
      well.style.fontSize = `${fontSizePx}px`;

      const lineLen = 60;
      for (let start = 0; start < rec.seq.length; start += lineLen) {
        const lineDiv = document.createElement("div");
        lineDiv.className = "fasta-seq-line";

        const numSpan = document.createElement("span");
        numSpan.className = "fasta-pos-num";
        numSpan.textContent = String(start + 1);
        lineDiv.appendChild(numSpan);

        const blocksDiv = document.createElement("span");
        blocksDiv.className = "fasta-blocks";

        for (let b = start; b < Math.min(start + lineLen, rec.seq.length); b += 10) {
          const blk = document.createElement("span");
          for (let ci = b; ci < Math.min(b + 10, rec.seq.length); ci++) {
            const ch = rec.seq[ci];
            const span = document.createElement("span");
            span.textContent = ch;
            span.style.color = aaColor(ch, colorScheme, refSeq[ci]);
            if (isMotif && motifIdx !== -1 && ci >= motifIdx && ci < motifIdx + q.length) {
              span.className = "fasta-motif-hit";
            }
            blk.appendChild(span);
          }
          blocksDiv.appendChild(blk);
        }

        lineDiv.appendChild(blocksDiv);
        well.appendChild(lineDiv);
      }

      card.appendChild(head);
      card.appendChild(well);
      container.appendChild(card);
    });
  }

  document.querySelectorAll("[data-fasta-view]").forEach((btn) => {
    btn.addEventListener("click", () => {
      viewMode = btn.dataset.fastaView;
      document.querySelectorAll("[data-fasta-view]").forEach((b) => b.classList.toggle("is-active", b === btn));
      renderFasta();
    });
  });

  document.querySelectorAll("[data-fasta-color]").forEach((btn) => {
    btn.addEventListener("click", () => {
      colorScheme = btn.dataset.fastaColor;
      document.querySelectorAll("[data-fasta-color]").forEach((b) => b.classList.toggle("is-active", b === btn));
      renderFasta();
    });
  });

  if (zoomInput && zoomVal) {
    zoomInput.addEventListener("input", () => {
      zoomPct = Number(zoomInput.value);
      zoomVal.textContent = `${zoomPct}%`;
      renderFasta();
    });
  }

  if (findInput) {
    findInput.addEventListener("input", () => {
      query = findInput.value;
      renderFasta();
    });
  }

  renderFasta();
}

/* --------------------------------------------------------------------------
   Tab 4: Authentic mol_viewer.py .pdb 3D Viewer
   -------------------------------------------------------------------------- */
const pdbEntries = {
  vina: {
    path: "assets/data/vina_best_complex.pdb",
    label: "vina_best_complex.pdb",
    hud: "<strong>vina_best_complex.pdb</strong> · 1LYZ + NAG (-5.741 kcal/mol)",
    summary: "<strong>1LYZ + NAG</strong><br>AutoDock Vina 1.2.7<br>Best affinity: -5.741 kcal/mol<br>11 pocket contacts · 9 poses"
  },
  nanobody: {
    path: "assets/data/rfantibody_best_complex.pdb",
    label: "rfantibody_best_complex.pdb",
    hud: "<strong>rfantibody_best_complex.pdb</strong> · PD-L1 (T) + Designed VHH (H)",
    summary: "<strong>PD-L1 + Designed VHH</strong><br>RFantibody + AntiFold<br>PRODIGY ΔG: -5.3 kcal/mol<br>FreeSASA: 13,040.06 Å²"
  }
};

let appMolControlsBound = false;

async function ensureAppPdbViewer(forceReload = false) {
  const viewport = document.getElementById("app-mol-viewport");
  if (!viewport) return;

  const entry = pdbEntries[appMolCurrentFileKey] || pdbEntries.vina;

  if (!forceReload && appMolLoadedFile === entry.path && appMolViewer) {
    appMolViewer.resize();
    return;
  }

  if (typeof window.$3Dmol === "undefined") {
    viewport.innerHTML = `<div style="padding:24px;color:#93A6B5;font-size:0.9rem;">3Dmol.js requires network access to render interactive WebGL structures. Staged file: <code>${entry.path}</code>.</div>`;
    return;
  }

  try {
    const res = await fetch(entry.path);
    if (!res.ok) throw new Error("PDB fetch failed");
    const pdbText = await res.text();

    viewport.innerHTML = "";
    appMolViewer = window.$3Dmol.createViewer(viewport, { backgroundColor: "#0F141A" });
    appMolViewer.addModel(pdbText, "pdb");
    applyMolStyle();
    appMolViewer.zoomTo();
    appMolViewer.render();
    appMolLoadedFile = entry.path;

    const hudLeft = document.getElementById("app-mol-hud-left");
    const sideSummary = document.getElementById("pdb-side-summary");
    if (hudLeft) hudLeft.innerHTML = entry.hud;
    if (sideSummary) sideSummary.innerHTML = entry.summary;

    if (!appMolControlsBound) {
      bindAppMolControls();
      appMolControlsBound = true;
    }
  } catch (err) {
    viewport.innerHTML = `<div style="padding:24px;color:#93A6B5;font-size:0.9rem;">Interactive 3Dmol preview unavailable in offline file mode (${err.message}). Serve <code>docs/</code> over HTTP or visit GitHub Pages.</div>`;
  }
}

function getMolColorSpec() {
  if (appMolColor === "spectrum") return { color: "spectrum" };
  if (appMolColor === "hydro") return { colorscheme: "amino" };
  if (appMolColor === "bfactor") return { colorscheme: { prop: "b", gradient: "roygb", min: 50, max: 95 } };
  if (appMolColor === "elem") return { colorscheme: "Jmol" };
  return { colorscheme: "chain" };
}

function applyMolStyle() {
  if (!appMolViewer) return;
  appMolViewer.removeAllSurfaces();
  appMolViewer.setStyle({}, {});
  const col = getMolColorSpec();

  if (appMolStyle === "stick") {
    appMolViewer.setStyle({ hetflag: false }, { stick: { radius: 0.16, ...col } });
  } else if (appMolStyle === "sphere") {
    appMolViewer.setStyle({ hetflag: false }, { sphere: { scale: 0.85, ...col } });
  } else if (appMolStyle === "surface") {
    appMolViewer.setStyle({ hetflag: false }, { cartoon: { ...col, opacity: 0.25 } });
    appMolViewer.addSurface(window.$3Dmol.SurfaceType.SES, { opacity: 0.88, ...col }, { hetflag: false });
  } else if (appMolStyle === "cartoon_surface") {
    appMolViewer.setStyle({ hetflag: false }, { cartoon: col });
    appMolViewer.addSurface(window.$3Dmol.SurfaceType.SES, { opacity: 0.55, color: "#64748B" }, { hetflag: false });
  } else {
    appMolViewer.setStyle({ hetflag: false }, { cartoon: col });
  }

  if (appMolShowPocket) {
    appMolViewer.setStyle({ hetflag: false, within: { distance: 4.5, sel: { hetflag: true } } }, {
      cartoon: col,
      stick: { radius: 0.14, colorscheme: "Jmol" }
    });
  }

  if (appMolShowLigands) {
    appMolViewer.setStyle({ hetflag: true }, { stick: { radius: 0.26, colorscheme: "greenCarbon" }, sphere: { scale: 0.24, colorscheme: "greenCarbon" } });
  }
  appMolViewer.render();
}

function bindAppMolControls() {
  const fileSelect = document.getElementById("app-mol-file-select");
  const styleSelect = document.getElementById("app-mol-style-select");
  const colorSelect = document.getElementById("app-mol-color-select");
  const ligBtn = document.getElementById("app-mol-ligands");
  const pocketBtn = document.getElementById("app-mol-pocket");
  const spinBtn = document.getElementById("app-mol-spin");
  const resetBtn = document.getElementById("app-mol-reset");

  if (fileSelect) {
    fileSelect.addEventListener("change", () => {
      appMolCurrentFileKey = fileSelect.value;
      ensureAppPdbViewer(true);
    });
  }

  if (styleSelect) {
    styleSelect.addEventListener("change", () => {
      appMolStyle = styleSelect.value;
      applyMolStyle();
    });
  }

  if (colorSelect) {
    colorSelect.addEventListener("change", () => {
      appMolColor = colorSelect.value;
      applyMolStyle();
    });
  }

  if (ligBtn) {
    ligBtn.addEventListener("click", () => {
      appMolShowLigands = !appMolShowLigands;
      ligBtn.classList.toggle("is-active", appMolShowLigands);
      applyMolStyle();
    });
  }

  if (pocketBtn) {
    pocketBtn.addEventListener("click", () => {
      appMolShowPocket = !appMolShowPocket;
      pocketBtn.classList.toggle("is-active", appMolShowPocket);
      applyMolStyle();
    });
  }

  if (spinBtn) {
    spinBtn.addEventListener("click", () => {
      appMolSpinning = !appMolSpinning;
      spinBtn.classList.toggle("is-active", appMolSpinning);
      if (appMolViewer) appMolViewer.spin(appMolSpinning ? "y" : false);
    });
  }

  if (resetBtn) {
    resetBtn.addEventListener("click", () => {
      if (appMolViewer) {
        appMolViewer.zoomTo();
        appMolViewer.render();
      }
    });
  }

  document.querySelectorAll("[data-pdb-file]").forEach((btn) => {
    btn.addEventListener("click", () => {
      appMolCurrentFileKey = btn.dataset.pdbFile;
      document.querySelectorAll("[data-pdb-file]").forEach((b) => b.classList.toggle("is-active", b === btn));
      ensureAppPdbViewer(true);
    });
  });
}

/* --------------------------------------------------------------------------
   Results Tab: PNG Figure + Python Script (.py) & GenBank (.gb) Viewers
   -------------------------------------------------------------------------- */
const resultsPngEntries = {
  ddg: {
    src: "assets/figures/f1/thermompnn_ddg_heatmap.png",
    alt: "ThermoMPNN Site-Saturation ddG Heatmap",
    py: `#!/usr/bin/env python3
"""Standalone reproduction script for the ThermoMPNN Site-Saturation ddG Heatmap."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
lines = (HERE / "ddg_matrix.tsv").read_text(encoding="utf-8").splitlines()
positions = [int(x) for x in lines[0].split("\\t")[1:]]
aas, rows_m = [], []
for ln in lines[1:]:
    parts = ln.split("\\t")
    aas.append(parts[0])
    rows_m.append([float(v) if v != "nan" else np.nan for v in parts[1:]])
grid = np.array(rows_m, dtype=float)

plt.rcParams.update({"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"})
fig, ax = plt.subplots(figsize=(min(22.0, max(9.2, 0.09 * len(positions) + 2.6)), 5.6), dpi=300, facecolor="#FFFFFF")
cmap = plt.get_cmap("coolwarm").copy()
cmap.set_bad("#3a424d")
im = ax.imshow(grid, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5, interpolation="nearest")
ax.set_yticks(range(len(aas))); ax.set_yticklabels(aas, fontsize=8.8, fontweight="bold")
fig.colorbar(im, ax=ax, shrink=0.88, pad=0.02)
fig.savefig(HERE / "thermompnn_ddg_heatmap.png", dpi=300, facecolor="#FFFFFF", bbox_inches="tight")`
  },
  md: {
    src: "assets/figures/f2/stability_dashboard.png",
    alt: "GROMACS MD Trajectory Stability Dashboard",
    py: `#!/usr/bin/env python3
"""Standalone reproduction script for the GROMACS MD Trajectory Stability Dashboard."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
rmsd_df = pd.read_csv(HERE / "rmsd_trace.tsv", sep="\\t")
rmsf_df = pd.read_csv(HERE / "rmsf_per_residue.tsv", sep="\\t")
extra_df = pd.read_csv(HERE / "gyration_hbonds.tsv", sep="\\t")

plt.rcParams.update({"figure.dpi": 300, "savefig.dpi": 300, "font.family": "sans-serif", "svg.fonttype": "none"})
fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2), dpi=300, facecolor="#FFFFFF")
fig.suptitle("GROMACS MD Trajectory Stability Analysis", fontsize=13.0, fontweight="bold")
axes[0, 0].plot(rmsd_df.iloc[:, 0], rmsd_df.iloc[:, 1], color="#2563EB", lw=1.6, label="Protein Backbone")
axes[0, 1].plot(rmsf_df.iloc[:, 0], rmsf_df.iloc[:, 1], color="#0D9488", lw=1.45)
fig.savefig(HERE / "stability_dashboard.png", dpi=300, facecolor="#FFFFFF", bbox_inches="tight")`
  },
  volcano: {
    src: "assets/figures/f5/volcano_plot.png",
    alt: "Differential Expression Volcano Plot",
    py: `#!/usr/bin/env python3
"""Standalone reproduction script for the Differential Expression Volcano Plot."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA_TSV = HERE / "volcano_data.tsv"
genes, lfcs, nlogp = [], [], []
with DATA_TSV.open("r", encoding="utf-8") as fh:
    headers = fh.readline().rstrip("\\n").split("\\t")
    col = {h: i for i, h in enumerate(headers)}
    for line in fh:
        p = line.rstrip("\\n").split("\\t")
        genes.append(p[col["gene"]]); lfcs.append(float(p[col["log2FC"]])); nlogp.append(float(p[col["neg_log10_pval"]]))

fig, ax = plt.subplots(figsize=(8.6, 6.2), dpi=300, facecolor="#FFFFFF")
ax.scatter(np.asarray(lfcs), np.asarray(nlogp), s=28, c="#2563EB", alpha=0.85)
ax.axvline(1.0, ls="--", color="#334155"); ax.axvline(-1.0, ls="--", color="#334155")
fig.savefig(HERE / "volcano_plot.png", dpi=300, facecolor="#FFFFFF", bbox_inches="tight")`
  }
};

function initResultsPngViewer() {
  const selectEl = document.getElementById("results-png-select");
  const stageEl = document.getElementById("results-png-stage");
  const imgEl = document.getElementById("results-png-img");
  const preEl = document.getElementById("results-png-script");
  const copyBtn = document.getElementById("results-copy-py-btn");
  const modeBtns = document.querySelectorAll("[data-png-mode]");
  if (!selectEl || !stageEl || !imgEl || !preEl) return;

  let mode = "figure";
  let key = selectEl.value || "ddg";

  function render() {
    const entry = resultsPngEntries[key] || resultsPngEntries.ddg;
    imgEl.src = entry.src;
    imgEl.alt = entry.alt;
    preEl.textContent = entry.py;
    stageEl.hidden = mode !== "figure";
    preEl.hidden = mode !== "script";
  }

  modeBtns.forEach((btn) => {
    btn.addEventListener("click", () => {
      mode = btn.dataset.pngMode;
      modeBtns.forEach((b) => b.classList.toggle("is-active", b === btn));
      render();
    });
  });

  selectEl.addEventListener("change", () => {
    key = selectEl.value;
    render();
  });

  if (copyBtn) {
    copyBtn.addEventListener("click", () => {
      const entry = resultsPngEntries[key] || resultsPngEntries.ddg;
      copyText(entry.py, copyBtn, "Copy .py");
    });
  }

  render();
}

const fallbackGbText = `LOCUS       pLocalBiolab_1LY    2782 bp    DNA     circular SYN 02-DEC-2026
DEFINITION  Annotated plasmid map for pLocalBiolab_1LYZ_Stabilized.
FEATURES             Location/Qualifiers
     CDS             1..364
                     /label="Lysozyme_Stabilized"
     misc_feature    365..2782
                     /label="pLocalBiolab_T7"
     promoter        2714..2733
                     /label="T7_promoter"
     RBS             2764..2769
                     /label="RBS_ShineDalgarno"
     RBS             complement(1936..1941)
                     /label="RBS_ShineDalgarno"
     tag             370..387
                     /label="His6_tag"
     terminator      454..501
                     /label="T7_terminator"
ORIGIN
        1 aaagtgtttg gccgttgcga actggcggcg gcgatgaaac gtcatggcct ggataactat
       61 cgtggctata gcctgggcaa ctgggtgtgc gcggcgaaat ttgaaagcaa ctttaacacc
      121 caggcgacca accgtaacac cgatggcagc accgattatg gcattttaca gattaacagc
//`;

async function initResultsGbViewer() {
  const mapEl = document.getElementById("results-gb-map");
  const featEl = document.getElementById("results-gb-features");
  const rawEl = document.getElementById("results-gb-raw");
  const modeBtns = document.querySelectorAll("[data-gb-mode]");
  if (!mapEl || !featEl || !rawEl) return;

  let gbText = fallbackGbText;
  try {
    const res = await fetch("assets/data/annotated_plasmid.gbk");
    if (res.ok) gbText = await res.text();
  } catch (_) {
    // Fallback for file:// viewing
  }
  rawEl.textContent = gbText;

  modeBtns.forEach((btn) => {
    btn.addEventListener("click", () => {
      const mode = btn.dataset.gbMode;
      modeBtns.forEach((b) => b.classList.toggle("is-active", b === btn));
      mapEl.hidden = mode !== "map";
      featEl.hidden = mode !== "features";
      rawEl.hidden = mode !== "raw";
    });
  });
}

/* --------------------------------------------------------------------------
   7 Flagship Pipelines & Actual Outputs
   -------------------------------------------------------------------------- */
const flagshipData = {
  f1: {
    title: "1. Enzyme Engineering: Evolution-Guided Stabilization & Cloning (1LYZ)",
    file: "flagship-1-enzyme-engineering.localbiolab.yaml · 19 steps",
    goal: "Improve the thermostability of hen egg-white lysozyme (1LYZ) without mutating evolutionarily conserved, structurally coevolving, or catalytic residues, then turn those top stabilizing mutations directly into wet-lab mutagenesis primers and a cloned E. coli expression plasmid.",
    stages: [
      { label: "PDBFixer + OpenMM + PROPKA3" },
      { label: "jackhmmer + CD-HIT + MAFFT + trimAl" },
      { label: "Shannon Entropy + plmDCA" },
      { label: "ThermoMPNN (PAUSE)", pause: true },
      { label: "Codon Opt + Q5 SDM + Gibson + Gel" }
    ],
    metrics: [
      { label: "Total Point Mutations Scanned", value: "820 evaluated" },
      { label: "Protected Conserved/DCA Sites", value: "98 masked (1,760 excl.)" },
      { label: "Target Protein", value: "1LYZ (Chain A)" },
      { label: "Cloning Outputs", value: "Q5 Primers + T7 .gbk + Gel" }
    ],
    figures: [
      { src: "assets/figures/f1/thermompnn_ddg_heatmap.png", title: "ThermoMPNN Site-Saturation ddG Heatmap", desc: "Free-energy stability predictions (kcal/mol) with conserved and coevolving residues masked." },
      { src: "assets/figures/f1/dca_contact_map.png", title: "L × L DCA Coevolution Contact Map", desc: "Direct Coupling Analysis residue pairs validated against the 3D crystal structure." },
      { src: "assets/figures/f1/shannon_entropy.png", title: "Per-Position Shannon Entropy", desc: "Identifies strongly conserved active-site positions locked from mutagenesis." },
      { src: "assets/figures/f1/propka_shifts.png", title: "PROPKA3 Ionizable pKa Shifts", desc: "Flags catalytic acids and bases prior to stability scanning." },
      { src: "assets/figures/f1/sdm_overview.png", title: "Q5 Site-Directed Mutagenesis Overview", desc: "Back-to-back Q5 mutagenesis primer design for top stabilizing substitutions." },
      { src: "assets/figures/f1/plasmid_map.png", title: "Circular T7 Expression Plasmid Map", desc: "Gibson-assembled E. coli expression construct rendered directly from GenBank." },
      { src: "assets/figures/f1/virtual_gel.png", title: "Diagnostic Restriction Digest Gel", desc: "Simulated agarose gel confirming expected banding for the cloned construct." }
    ]
  },
  f2: {
    title: "2. Structure-Based Drug Discovery: Pocket to Docked GROMACS MD",
    file: "flagship-2-drug-discovery-gromacs-md.localbiolab.yaml · 13 steps",
    goal: "Screen a small-molecule candidate (NAG, or any custom SMILES) against a protein receptor (1LYZ), dock it into the highest-scoring binding cavity, inspect non-covalent interactions, and validate whether the complex stays stably bound in explicit water during molecular dynamics.",
    stages: [
      { label: "PDBFixer + Ramachandran + P2Rank" },
      { label: "SMILES 3D + ADMET Screen" },
      { label: "AutoDock Vina + PLIP (PAUSE)", pause: true },
      { label: "ACPYPE GAFF2 + 4-Stage GROMACS MD" },
      { label: "Stability Dashboard" }
    ],
    metrics: [
      { label: "Best AutoDock Vina Affinity", value: "-5.741 kcal/mol" },
      { label: "Binding Pocket Contacts", value: "11 residues (9 poses)" },
      { label: "Explicit-Solvent MD System", value: "24,176 atoms (TIP3P)" },
      { label: "Forcefield / Salt", value: "amber99sb-ildn · 0.15 M" }
    ],
    figures: [
      { src: "assets/figures/f2/stability_dashboard.png", title: "4-Panel GROMACS Stability Dashboard", desc: "Backbone/ligand RMSD, per-residue RMSF, radius of gyration, and hydrogen bonds." },
      { src: "assets/figures/f2/md_contacts_plot.png", title: "Pocket Contact Persistence", desc: "Tracks ligand-receptor contact persistence across the explicit-solvent MD trajectory." },
      { src: "assets/figures/f2/ligand_admet_card.png", title: "2D Ligand & ADMET Card", desc: "Lipinski/Veber drug-likeness, QED, TPSA, cLogP, and PAINS alerts for NAG." },
      { src: "assets/figures/f2/ramachandran_plot.png", title: "Receptor Ramachandran QC", desc: "Validates backbone dihedral geometry prior to pocket detection and docking." }
    ]
  },
  f3: {
    title: "3. De Novo Enzyme Design: All-Atom Pocket to Predicted Kinetics",
    file: "flagship-3-denovo-enzyme-design.localbiolab.yaml · 8 steps",
    goal: "Generate a brand-new 120-residue enzyme scaffold around a small-molecule ligand (OQO from 7V11), design its binding-pocket sequence, verify whether the sequence independently refolds into the designed pocket geometry, and predict catalytic turnover kinetics.",
    stages: [
      { label: "7V11 Template + Substrate SDF" },
      { label: "RFdiffusion3 Backbone (PAUSE)", pause: true },
      { label: "LigandMPNN + Boltz-2 Co-Fold" },
      { label: "Kabsch scRMSD + Active-Site QC" },
      { label: "CataPro Kinetics" }
    ],
    metrics: [
      { label: "Scaffold Length", value: "120 residues (RFD3)" },
      { label: "Boltz-2 Refold pLDDT", value: "61.09 mean pLDDT" },
      { label: "Self-Consistency RMSD / TM", value: "9.992 Å · TM 0.2584" },
      { label: "Active-Site Geometry QC", value: "FAIL (3 clash residues caught)" }
    ],
    figures: [
      { src: "assets/figures/f3/catapro_kinetics.png", title: "CataPro Predicted Kinetics", desc: "Predicted kcat, Km, and catalytic efficiency (kcat/Km) for designed sequences." },
      { src: "assets/figures/f3/structure_rmsd_profile.png", title: "RFD3 vs. Boltz-2 scRMSD Profile", desc: "Per-residue Cα deviation comparing diffused backbone to independent co-fold." },
      { src: "assets/figures/f3/catalytic_geometry_plot.png", title: "Active-Site Theozyme Geometry QC", desc: "Flags heavy-atom clashes and H-bond distance violations before wet-lab synthesis." }
    ]
  },
  f4: {
    title: "4. De Novo Therapeutic Nanobody Design & Epitope Affinity (PD-L1)",
    file: "flagship-4-denovo-nanobody-design.localbiolab.yaml · 9 steps",
    goal: "Design a de novo therapeutic single-domain antibody (nanobody / VHH) targeting human PD-L1 (5O45), optimize its CDR1–CDR3 loop sequences, annotate IMGT CDR boundaries, and estimate binding affinity and buried interface area.",
    stages: [
      { label: "PD-L1 5O45 Fix + 3EAK HLT Prep" },
      { label: "RFantibody CDR Diffusion (PAUSE)", pause: true },
      { label: "AntiFold Sequence Design" },
      { label: "AbNumber IMGT CDRs" },
      { label: "PRODIGY Affinity + FreeSASA" }
    ],
    metrics: [
      { label: "PRODIGY Binding ΔG", value: "-5.3 kcal/mol" },
      { label: "Predicted Kd (25 °C)", value: "130 µM (0.00013 M)" },
      { label: "FreeSASA Complex Area", value: "13,040.06 Å² (244 res)" },
      { label: "IMGT Germline Match", value: "IGHV3-23*04 / IGHJ1*01" }
    ],
    isNanobody3D: true
  },
  f5: {
    title: "5. Transcriptomics: Raw RNA-Seq Reads to Differential Expression & Pathways",
    file: "flagship-5-rnaseq-transcriptomics.localbiolab.yaml · 9 steps",
    goal: "Take raw FASTQ RNA-Seq reads from a newly sequenced sample, quality-trim and quantify them against a reference transcriptome, merge the new sample straight into an existing replicate cohort count matrix, and identify enriched pathways.",
    stages: [
      { label: "FASTQ + Transcriptome + Cohort Import" },
      { label: "fastp QC + Salmon Cohort Merge" },
      { label: "Differential Expression (PAUSE)", pause: true },
      { label: "Volcano & MA Plots" },
      { label: "PCA Heatmap + GO Enrichment" }
    ],
    metrics: [
      { label: "Cohort Design", value: "ctrl_1..3 vs treat_1..4" },
      { label: "Significantly Upregulated", value: "10 genes (FDR < 0.05)" },
      { label: "Significantly Downregulated", value: "10 genes (|log2FC| ≥ 1)" },
      { label: "Top Up / Down Hits", value: "DNAJB1, HSPA1A / PLK1, CDK1" }
    ],
    figures: [
      { src: "assets/figures/f5/volcano_plot.png", title: "Differential Expression Volcano Plot", desc: "Highlights significantly up- and downregulated genes across merged replicates." },
      { src: "assets/figures/f5/clustered_heatmap.png", title: "Sample-Clustered Z-Score Heatmap", desc: "Separates treated and control samples cleanly across differentially expressed genes." },
      { src: "assets/figures/f5/pca_plot.png", title: "Principal Component Analysis (PCA)", desc: "Verifies that the newly quantified treat_4 sample clusters with treat_1..3." },
      { src: "assets/figures/f5/pathway_dotplot.png", title: "GO Biological Process Enrichment", desc: "Dot plot of enriched biological pathways ranked by FDR and gene ratio." },
      { src: "assets/figures/f5/ma_plot.png", title: "MA Plot (Mean Expression vs. log2FC)", desc: "Checks fold-change variance across expression abundance." }
    ]
  },
  f6: {
    title: "6. Microbial Genomics: NGS Variant Calling & Operon Annotation",
    file: "flagship-6-microbial-genomics-variants.localbiolab.yaml · 10 steps",
    goal: "Call SNPs and indels from microbial sequencing reads against a reference genome or plasmid, determine exact protein-level coding consequences, and annotate bacterial promoters, RBSs, terminators, and ORFs.",
    stages: [
      { label: "fastp QC + Minimap2 + Samtools" },
      { label: "BCFtools Variant Call (PAUSE)", pause: true },
      { label: "Promoter / RBS / Terminator Scan" },
      { label: "Coding Variant Effect Annotation" },
      { label: "Prodigal ORFs + Protein Profiling" }
    ],
    metrics: [
      { label: "Reference Length", value: "600 bp (CDS 144..287)" },
      { label: "Variants Called", value: "2 total (1 missense, 1 non-coding)" },
      { label: "Wild-Type / Mutant ORF", value: "47 aa predicted protein" },
      { label: "Operon Elements", value: "σ70 promoters, RBS, terminators" }
    ],
    figures: [
      { src: "assets/figures/f6/operon_map.png", title: "Bacterial Operon & Regulatory Map", desc: "Annotates σ70 promoters, Shine-Dalgarno RBSs, ORFs, and Rho-independent terminators." },
      { src: "assets/figures/f6/orf_length_gc.png", title: "Prodigal ORF Length & GC Distribution", desc: "Ab initio prokaryotic gene prediction profile across the sequenced contig." },
      { src: "assets/figures/f6/kyte_doolittle_hydropathy.png", title: "Kyte-Doolittle Protein Hydropathy", desc: "Profiles predicted ORF proteins for hydrophobicity, charge, and solubility." }
    ]
  },
  f7: {
    title: "7. Synthetic Biology: mRNA/RBS Optimization, Cloning & Sanger QC",
    file: "flagship-7-synbio-mrna-cloning.localbiolab.yaml · 12 steps",
    goal: "Start from human beta-globin (NCBI NM_000518.5) and simultaneously engineer (a) a uridine-depleted human mRNA + siRNA knockdown panel and (b) an E. coli expression plasmid verified against Sanger sequencing clone traces.",
    stages: [
      { label: "NCBI Entrez NM_000518.5 + ORF" },
      { label: "mRNA Stability + siRNA Panel" },
      { label: "E. coli Codon Opt (PAUSE)", pause: true },
      { label: "OSTIR RBS + ViennaRNA 5'-UTR Fold" },
      { label: "Gibson Plasmid + Sanger QC" }
    ],
    metrics: [
      { label: "NCBI Input Record", value: "NM_000518.5 (Human HBB)" },
      { label: "Sanger Clone Alignment", value: "99.55% identity (444 bp)" },
      { label: "Sanger QC Verdict", value: "FRAMESHIFT ALERT (2 variants)" },
      { label: "Parallel Design Branches", value: "Human mRNA/siRNA + E. coli T7" }
    ],
    figures: [
      { src: "assets/figures/f7/mrna_folding_profile.png", title: "Uridine-Depleted mRNA Folding Profile", desc: "Optimizes human codon usage and 5'-end ribosome accessibility while reducing uridine." },
      { src: "assets/figures/f7/rna_accessibility_profile.png", title: "21-nt siRNA Target Accessibility", desc: "Ranks siRNA knockdown candidates against local target secondary structure." },
      { src: "assets/figures/f7/ostir_rbs_plot.png", title: "OSTIR RBS Translation Initiation Rate", desc: "Predicts bacterial translation initiation strength across the engineered 5'-UTR." },
      { src: "assets/figures/f7/rnafold_mfe.png", title: "ViennaRNA 5'-UTR Minimum Free Energy", desc: "Base-pair probability and MFE secondary structure around the start codon." },
      { src: "assets/figures/f7/plasmid_map.png", title: "Assembled T7 Construct Plasmid Map", desc: "Circular plasmid map showing Gibson-cloned HBB insert and diagnostic features." },
      { src: "assets/figures/f7/sanger_quality_map.png", title: "Sanger Sequencing Clone Verification", desc: "Flags the exact 2 variants and frameshift relative to the expected insert." }
    ]
  }
};

let nbMolViewer = null;
let nbSpinning = false;

function initFlagships() {
  const pills = document.querySelectorAll("[data-flagship]");
  const detail = document.getElementById("flagship-detail");
  if (!detail) return;

  function renderFlagship(id) {
    const data = flagshipData[id];
    if (!data) return;

    pills.forEach((p) => p.setAttribute("aria-selected", String(p.dataset.flagship === id)));

    const stagesHtml = data.stages
      .map((s) => `<span class="stage-chip ${s.pause ? "is-pause" : ""}">${escapeHtml(s.label)}</span>`)
      .join("");

    const metricsHtml = data.metrics
      .map((m) => `<div class="specimen-metric-box"><span>${escapeHtml(m.label)}</span><strong class="tabular-nums">${escapeHtml(m.value)}</strong></div>`)
      .join("");

    let bodyHtml = "";
    if (data.isNanobody3D) {
      bodyHtml = `
        <div class="nanobody-showcase">
          <div class="nanobody-3d-box">
            <div class="mol-overlay-controls">
              <button type="button" class="mol-btn is-active" data-nb-style="chains">PD-L1 + VHH Chains</button>
              <button type="button" class="mol-btn" data-nb-style="surface">Interface Surface</button>
              <button type="button" class="mol-btn" id="nb-spin-btn">Spin</button>
              <button type="button" class="mol-btn" id="nb-reset-btn">Reset</button>
            </div>
            <div class="nanobody-3d-canvas" id="nb-mol-viewport"></div>
          </div>

          <div class="nanobody-table-box">
            <h4>Real Output: IMGT CDR Annotations (antibody_cdrs.tsv)</h4>
            <p style="margin:0;font-size:0.85rem;color:#475569;">
              Flagship 4 produces 3D complex structures (<code>rfantibody_best_complex.pdb</code>, <code>freesasa_annotated.pdb</code>) and tabular biophysical scores rather than static 2D charts. Rotate the live complex on the left.
            </p>
            <div class="data-table-wrap">
              <table class="data-table">
                <thead>
                  <tr><th>Design</th><th>CDR1</th><th>CDR2</th><th>CDR3</th></tr>
                </thead>
                <tbody>
                  <tr><td>input</td><td>GGGGGGGS</td><td>IGGGGGGT</td><td>AAGGGGGGG</td></tr>
                  <tr><td>design_1</td><td>GGSFSGYS</td><td>IGGGGDST</td><td>AAGGGGGGD</td></tr>
                  <tr><td>design_2</td><td>GGSFSFYS</td><td>IGGGGDST</td><td>AAGGGGGGY</td></tr>
                  <tr><td>design_3</td><td>GGSFSFYS</td><td>IGGGGDSS</td><td>AAGGGGGGY</td></tr>
                  <tr><td>design_4</td><td>GGSFSGYS</td><td>IGGGGDST</td><td>AAGGGGGGY</td></tr>
                </tbody>
              </table>
            </div>
            <div style="font-size:0.8rem;color:#475569;">
              <strong>Chain T:</strong> PD-L1 target antigen (5O45) · <strong>Chain H:</strong> Designed alpaca VHH (IGHV3-23*04)
            </div>
          </div>
        </div>`;
    } else {
      const platesHtml = data.figures
        .map(
          (fig, idx) => `
          <figure class="figure-plate" style="margin:0;">
            <button type="button" class="figure-trigger" data-lightbox-flagship="${id}" data-lightbox-idx="${idx}" aria-label="Zoom ${escapeHtml(fig.title)}">
              <img src="${fig.src}" alt="${escapeHtml(fig.title)}" loading="lazy">
            </button>
            <figcaption class="figure-caption">
              <strong>${escapeHtml(fig.title)}</strong>
              <span>${escapeHtml(fig.desc)}</span>
              <span class="figure-provenance">PNG · SVG · reproduce_*.py</span>
            </figcaption>
          </figure>`
        )
        .join("");
      bodyHtml = `<div class="figure-grid">${platesHtml}</div>`;
    }

    detail.innerHTML = `
      <div class="specimen-top">
        <div class="specimen-title-wrap">
          <h3>${escapeHtml(data.title)}</h3>
          <p class="specimen-goal">${escapeHtml(data.goal)}</p>
        </div>
        <div class="specimen-file-meta">${escapeHtml(data.file)}</div>
      </div>
      <div class="stage-strip" aria-label="Workflow stages">${stagesHtml}</div>
      <div class="specimen-metrics">${metricsHtml}</div>
      ${bodyHtml}
    `;

    if (data.isNanobody3D) {
      initNanobodyViewer();
    }
  }

  pills.forEach((pill) => {
    pill.addEventListener("click", () => renderFlagship(pill.dataset.flagship));
  });

  renderFlagship("f1");
}

async function initNanobodyViewer() {
  const el = document.getElementById("nb-mol-viewport");
  if (!el) return;

  if (typeof window.$3Dmol === "undefined") {
    el.innerHTML = `<div style="padding:24px;color:#93A6B5;font-size:0.9rem;">3Dmol.js requires network access to render <code>rfantibody_best_complex.pdb</code>.</div>`;
    return;
  }

  try {
    const res = await fetch("assets/data/rfantibody_best_complex.pdb");
    if (!res.ok) throw new Error("Failed to load nanobody PDB");
    const pdb = await res.text();

    nbMolViewer = window.$3Dmol.createViewer(el, { backgroundColor: "#0B1015" });
    nbMolViewer.addModel(pdb, "pdb");
    applyNbStyle("chains");
    nbMolViewer.zoomTo();
    nbMolViewer.render();

    document.querySelectorAll("[data-nb-style]").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("[data-nb-style]").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        applyNbStyle(btn.dataset.nbStyle);
      });
    });

    const spinBtn = document.getElementById("nb-spin-btn");
    if (spinBtn) {
      spinBtn.addEventListener("click", () => {
        nbSpinning = !nbSpinning;
        spinBtn.classList.toggle("is-active", nbSpinning);
        nbMolViewer.spin(nbSpinning ? "y" : false);
      });
    }

    const resetBtn = document.getElementById("nb-reset-btn");
    if (resetBtn) {
      resetBtn.addEventListener("click", () => {
        nbMolViewer.zoomTo();
        nbMolViewer.render();
      });
    }
  } catch (err) {
    el.innerHTML = `<div style="padding:24px;color:#93A6B5;font-size:0.9rem;">Serve <code>docs/</code> over HTTP or open via GitHub Pages to rotate <code>rfantibody_best_complex.pdb</code> (${err.message}).</div>`;
  }
}

function applyNbStyle(mode) {
  if (!nbMolViewer) return;
  nbMolViewer.removeAllSurfaces();
  nbMolViewer.setStyle({}, {});
  nbMolViewer.setStyle({ chain: "T" }, { cartoon: { color: "#64748B" } });
  nbMolViewer.setStyle({ chain: "H" }, { cartoon: { color: "#10B981" } });
  if (mode === "surface") {
    nbMolViewer.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: 0.45, color: "#94A3B8" }, { chain: "T" });
    nbMolViewer.setStyle({ chain: "H" }, { cartoon: { color: "#10B981" }, stick: { radius: 0.12, colorscheme: "greenCarbon" } });
  }
  nbMolViewer.render();
}

/* --------------------------------------------------------------------------
   90-Tool Modular Catalog (10 Categories)
   -------------------------------------------------------------------------- */
const toolCategories = [
  {
    id: "all",
    name: "All Categories (90)",
    tools: []
  },
  {
    id: "data-input",
    name: "Data Input (6)",
    tools: [
      "alphafold-db-fetch (Online)", "local-file-import", "ncbi-entrez-fetch (Online)",
      "rcsb-pdb-fetch (Online)", "smiles-ligand", "uniprot-fetch (Online)"
    ]
  },
  {
    id: "dna-cloning",
    name: "DNA, Cloning & SynBio (16)",
    tools: [
      "codon-optimize", "crispr-grna-finder", "dna-revcomp", "dna-translate", "insilico-pcr",
      "mrna-stability-design", "mutagenesis-primer-design", "ostir-rbs", "plasmid-assemble",
      "plasmid-map", "primer-design", "promoter-terminator-scan", "restriction-digest",
      "rna-duplex-hybrid", "sanger-verify", "viennarna-fold"
    ]
  },
  {
    id: "sequence-qc",
    name: "Sequence QC (4)",
    tools: ["cd-hit", "seq-length-filter", "seq-reformat", "seq-stats"]
  },
  {
    id: "genomics-ngs",
    name: "Genomics & NGS (7)",
    tools: [
      "bcftools-call", "fastp-qc", "minimap2-align", "prodigal-orf-predict",
      "rnaseq-quant", "samtools-bam", "variant-effect-annotate"
    ]
  },
  {
    id: "homology",
    name: "Homology & Motifs (6)",
    tools: [
      "blast-dna (Online/Local)", "hmmer-profile", "jackhmmer (Online/Local)",
      "mmseqs2-search", "motif-scan (Online/Local)", "pairwise-align"
    ]
  },
  {
    id: "alignment",
    name: "Alignment (4)",
    tools: ["mafft-align", "muscle-align", "rna-alifold", "trimal-trim"]
  },
  {
    id: "analysis",
    name: "Evolution & Analysis (12)",
    tools: [
      "catapro-kinetics", "dca-coevolution", "diff-expr-stats", "enzyme-kinetics-assay",
      "iqtree-phylo", "pathway-enrichment", "pca-heatmap", "protein-props",
      "shannon-entropy", "tmbed", "volcano-plot", "wetlab-group-stats"
    ]
  },
  {
    id: "structure",
    name: "3D Structure & MD (16)",
    tools: [
      "boltz-cofold", "dssp-secstruct", "foldseek-search (Online/Local)", "freesasa-sasa",
      "gromacs-ligand-prep", "gromacs-md", "gromacs-stability", "gromacs-system-prep",
      "openfold3", "openmm-relax", "pdbfixer-prep", "prodigy-affinity",
      "propka-pka", "ramachandran-qc", "structure-rmsd", "usalign-align"
    ]
  },
  {
    id: "protein-design",
    name: "Protein Design (11)",
    tools: [
      "abnumber-cdr", "antibody-hlt-prep", "antifold", "enzyme-active-site-qc",
      "ligandmpnn", "proteinmpnn", "rfantibody", "rfdiffusion-aa", "rfdiffusion3",
      "rfdiffusion4", "thermompnn"
    ]
  },
  {
    id: "docking",
    name: "Docking & Cheminformatics (8)",
    tools: [
      "autodock-gpu", "autodock-prep", "autodock-vina", "cyscore",
      "fpocket-detect", "ligand-admet", "p2rank-pockets", "plip-interactions"
    ]
  }
];

function initToolCatalog() {
  const pillsWrap = document.getElementById("category-pills");
  const gridWrap = document.getElementById("tool-chip-grid");
  const countBadge = document.getElementById("catalog-count");
  if (!pillsWrap || !gridWrap) return;

  const allTools = toolCategories.slice(1).flatMap((c) => c.tools);
  toolCategories[0].tools = allTools;

  function renderCategory(catId) {
    const cat = toolCategories.find((c) => c.id === catId) || toolCategories[0];
    pillsWrap.querySelectorAll(".cat-pill").forEach((b) => {
      b.classList.toggle("is-active", b.dataset.cat === cat.id);
    });
    countBadge.textContent = `Showing ${cat.tools.length} tool${cat.tools.length === 1 ? "" : "s"}`;
    gridWrap.innerHTML = cat.tools
      .map((item) => {
        const match = item.match(/^([^\s]+)\s+\((.+)\)$/);
        if (match) {
          return `<span class="tool-chip">${escapeHtml(match[1])}<em>${escapeHtml(match[2])}</em></span>`;
        }
        return `<span class="tool-chip">${escapeHtml(item)}</span>`;
      })
      .join("");
  }

  pillsWrap.innerHTML = toolCategories
    .map((c) => `<button type="button" class="cat-pill" data-cat="${c.id}">${escapeHtml(c.name)}</button>`)
    .join("");

  pillsWrap.querySelectorAll(".cat-pill").forEach((btn) => {
    btn.addEventListener("click", () => renderCategory(btn.dataset.cat));
  });

  renderCategory("all");
}

/* --------------------------------------------------------------------------
   Lightbox Modal
   -------------------------------------------------------------------------- */
function initLightbox() {
  const modal = document.getElementById("lightbox");
  const imgEl = document.getElementById("lightbox-img");
  const titleEl = document.getElementById("lightbox-title");
  const capEl = document.getElementById("lightbox-caption");
  const closeBtn = document.getElementById("lightbox-close");
  const prevBtn = document.getElementById("lightbox-prev");
  const nextBtn = document.getElementById("lightbox-next");
  if (!modal) return;

  let activeList = [];
  let activeIndex = 0;

  function showSlide(index) {
    if (!activeList.length) return;
    activeIndex = (index + activeList.length) % activeList.length;
    const item = activeList[activeIndex];
    imgEl.src = item.src;
    imgEl.alt = item.title;
    titleEl.textContent = item.title;
    capEl.textContent = item.desc;
  }

  function close() {
    modal.classList.remove("is-open");
  }

  document.addEventListener("click", (e) => {
    const trigger = e.target.closest("[data-lightbox-flagship]");
    if (!trigger) return;
    const fId = trigger.dataset.lightboxFlagship;
    const idx = Number(trigger.dataset.lightboxIdx || 0);
    if (!flagshipData[fId] || !flagshipData[fId].figures) return;
    activeList = flagshipData[fId].figures;
    showSlide(idx);
    modal.classList.add("is-open");
    closeBtn.focus();
  });

  closeBtn.addEventListener("click", close);
  prevBtn.addEventListener("click", () => showSlide(activeIndex - 1));
  nextBtn.addEventListener("click", () => showSlide(activeIndex + 1));

  modal.addEventListener("click", (e) => {
    if (e.target === modal) close();
  });

  document.addEventListener("keydown", (e) => {
    if (!modal.classList.contains("is-open")) return;
    if (e.key === "Escape") close();
    if (e.key === "ArrowLeft") showSlide(activeIndex - 1);
    if (e.key === "ArrowRight") showSlide(activeIndex + 1);
  });
}

/* --------------------------------------------------------------------------
   Copy Helpers
   -------------------------------------------------------------------------- */
function initCopyButtons() {
  const cliBtn = document.getElementById("copy-cli-btn");
  const cliPre = document.getElementById("cli-snippet");
  if (cliBtn && cliPre) {
    cliBtn.addEventListener("click", () => copyText(cliPre.textContent, cliBtn, "Copy"));
  }
}

async function copyText(text, btn, defaultLabel) {
  try {
    await navigator.clipboard.writeText(text);
    btn.textContent = "Copied";
    setTimeout(() => {
      btn.textContent = defaultLabel;
    }, 1600);
  } catch (_) {
    btn.textContent = "Copy failed";
    setTimeout(() => {
      btn.textContent = defaultLabel;
    }, 1600);
  }
}

function escapeHtml(str) {
  return String(str)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

/* --------------------------------------------------------------------------
   Latest Windows Installer Auto-Resolver
   -------------------------------------------------------------------------- */
async function initLatestReleaseDownload() {
  const links = document.querySelectorAll("a[data-latest-exe]");
  if (!links.length) return;

  const apiUrl = "https://api.github.com/repos/vekaspersen-commits/LocalBiolab/releases/latest";
  try {
    const res = await fetch(apiUrl, {
      headers: { Accept: "application/vnd.github+json" },
    });
    if (!res.ok) return;

    const release = await res.json();
    const assets = Array.isArray(release.assets) ? release.assets : [];
    const exeAsset =
      assets.find((a) => /setup.*\.exe$/i.test(a.name)) ||
      assets.find((a) => /\.exe$/i.test(a.name));
    if (!exeAsset || !exeAsset.browser_download_url) return;

    const tag = release.tag_name || "";
    links.forEach((link) => {
      link.href = exeAsset.browser_download_url;
      link.setAttribute("download", exeAsset.name);
      link.title = tag ? `Download ${exeAsset.name} (${tag})` : `Download ${exeAsset.name}`;
    });

    const nameEl = document.getElementById("latest-exe-name");
    if (nameEl) {
      nameEl.textContent = exeAsset.name;
    }
  } catch (_) {
    // Keep the static /releases/latest/download/ fallback href on network or rate-limit errors.
  }
}
