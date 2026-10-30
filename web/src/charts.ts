import { bindTip, niceMax } from "./util";

const NS = "http://www.w3.org/2000/svg";

const PAPER = "#ffffff";
const INK = "#111111";
const MUTED = "#52525b";
const AXIS = "#a1a1aa";
const GRID = "#e4e4e7";
const SELECT = "#111111";
const RANGE = "#2563eb";
const GHOST_BAND = "#e4e4e7";

export type BarSeries = {
  name: string;
  color: string;
  values: (number | null)[];
  stack?: string;
  hollow?: boolean;
  colors?: (string | undefined)[];
  kind?: string;
  /** Draw this segment's count on the bar when the slice is tall enough. */
  mark?: boolean;
};

export type GhostNote = { name: string; color: string; count: number };

export type BarHit = {
  group: string;
  series: string | null;
  kind?: string;
  value?: number;
  gi: number;
  si?: number;
  shift?: boolean;
  xZero?: boolean;
};

export type RangeHit = { gi0: number; gi1: number; series: string | null };

export type GroupedOpt = {
  yMax: number;
  yTitle?: string;
  xTitle?: string;
  tickFmt: (v: number) => string;
  barFmt: (v: number) => string;
  noBarLabels?: boolean;
  single?: boolean;
  ghost?: (GhostNote[] | null)[];
  xLabel?: (lab: string, gi: number) => string;
  tipAll?: boolean;
  xs?: (number | string)[];
  selected?: { tool: string; bin: number | string } | null;
  selectedRange?: { tool: string; bins?: (number | string)[]; lo?: number; hi?: number } | null;
  onBar?: ((hit: BarHit) => void) | null;
  onRange?: ((hit: RangeHit) => void) | null;
};

function svgEl(tag: string, attrs: Record<string, string>): SVGElement {
  const el = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, v);
  return el;
}

export function groupedBars(groupLabels: string[], series: BarSeries[], opt: GroupedOpt): SVGSVGElement {
  const hasY = !!opt.yTitle;
  const hasX = !!opt.xTitle;
  const nG = Math.max(groupLabels.length, 1);
  const stackOf = (s: BarSeries) => s.stack || s.name;
  const stackIds: string[] = [];
  for (const s of series) {
    const id = stackOf(s);
    if (!stackIds.includes(id)) stackIds.push(id);
  }
  const nStacks = Math.max(stackIds.length, 1);
  const yMax = opt.yMax > 0 ? opt.yMax : 1;
  const sampleLab = opt.noBarLabels ? "" : opt.barFmt(yMax);
  const labW = Math.max(sampleLab.length, 1) * 6.6;
  const rotateLabs = !opt.noBarLabels && (nStacks >= 2 || labW > 18);
  // Center-to-center pitch so −45° value labels clear neighbors (~labW·√½ + pad).
  const labelPitch = !opt.noBarLabels
    ? Math.ceil((rotateLabs ? labW * Math.SQRT1_2 : labW) + (rotateLabs ? 10 : 4))
    : 12;
  const gap = rotateLabs ? Math.max(6, Math.round(labelPitch * 0.35)) : 2;
  const minBar = !opt.noBarLabels
    ? Math.max(rotateLabs ? 8 : 12, labelPitch - gap)
    : 10;
  // Fill more of each group when we widened for labels.
  const innerFrac = opt.single ? 0.42 : (rotateLabs ? 0.9 : 0.72);
  const minInner = opt.single ? minBar : minBar * nStacks + gap * Math.max(nStacks - 1, 0);
  const minGw = Math.ceil(minInner / innerFrac) + 8;
  const xTickSize = nG > 20 ? 10 : 12;
  let maxXLab = 1;
  for (let i = 0; i < groupLabels.length; i++) {
    const raw = groupLabels[i] ?? "";
    const lab = opt.xLabel ? opt.xLabel(raw, i) : raw;
    if (lab.length > maxXLab) maxXLab = lab.length;
  }
  // −45° labels hang down-left; pad left/bottom so long names stay inside the viewBox.
  const xLabPad = Math.min(200, Math.max(56, Math.ceil(maxXLab * xTickSize * 0.62)));
  const L = (hasY ? 78 : 58) + Math.min(36, Math.ceil(xLabPad * 0.28));
  const R = rotateLabs ? Math.max(28, Math.ceil(labW * Math.SQRT1_2 + 12)) : 28;
  const basePlotW = 920 - L - R;
  const plotW = Math.max(basePlotW, nG * minGw);
  const W = L + plotW + R;
  const gW = plotW / nG;
  const inner = gW * innerFrac;
  const barW = opt.single ? inner : Math.max(1, (inner - gap * (nStacks - 1)) / nStacks);
  const T = rotateLabs ? Math.max(56, Math.ceil(labW * Math.SQRT1_2 + 20)) : 32;
  const B = (hasX ? 22 : 8) + xLabPad;
  const H = 360 + (T - 32) + (B - 44);
  const plotH = H - T - B;
  const wide = plotW > basePlotW + 1;

  const svg = svgEl("svg", {
    viewBox: `0 0 ${W} ${H}`,
    width: String(W),
    height: String(H),
    role: "img",
    preserveAspectRatio: "xMinYMid meet",
  }) as SVGSVGElement;
  svg.style.maxWidth = "none";
  if (wide) {
    svg.setAttribute("data-wide", "1");
    svg.style.width = `${W}px`;
    svg.style.height = `${H}px`;
  } else {
    svg.style.width = "100%";
    svg.style.height = "auto";
  }

  svg.appendChild(svgEl("rect", {
    x: "0", y: "0", width: String(W), height: String(H), fill: PAPER,
  }));

  for (const t of [0, 0.5, 1]) {
    const y = T + plotH * (1 - t);
    svg.appendChild(svgEl("line", {
      x1: String(L), x2: String(L + plotW), y1: String(y), y2: String(y),
      stroke: t === 0 ? AXIS : GRID, "stroke-width": "1",
    }));
    const tick = opt.tickFmt(t * yMax);
    if (!tick) continue;
    const lab = svgEl("text", {
      x: String(L - 10), y: String(y + 4), fill: MUTED,
      "font-size": "12", "text-anchor": "end",
      "font-family": "ui-sans-serif, system-ui, sans-serif",
    });
    lab.textContent = tick;
    svg.appendChild(lab);
  }
  if (hasY) {
    const yMid = T + plotH / 2;
    const yt = svgEl("text", {
      x: "14", y: String(yMid), fill: MUTED,
      "font-size": "12", "text-anchor": "middle",
      "font-family": "ui-sans-serif, system-ui, sans-serif",
      transform: `rotate(-90 14 ${yMid})`,
    });
    yt.textContent = opt.yTitle ?? "";
    svg.appendChild(yt);
  }
  if (hasX) {
    const xt = svgEl("text", {
      x: String(L + plotW / 2), y: String(H - 8), fill: MUTED,
      "font-size": "12", "text-anchor": "middle",
      "font-family": "ui-sans-serif, system-ui, sans-serif",
    });
    xt.textContent = opt.xTitle ?? "";
    svg.appendChild(xt);
  }

  type BrushBar = { gi: number; rect: SVGElement; hollow: boolean; color: string };
  const brushBars: BrushBar[] = [];
  const rangeBand = svgEl("rect", {
    x: String(L), y: String(T), width: "0", height: String(plotH),
    fill: RANGE, opacity: "0", "pointer-events": "none",
  });
  svg.appendChild(rangeBand);

  const barPicked = (sid: string, xVal: number | string | null | undefined) => {
    if (xVal == null) return false;
    if (opt.selectedRange && sid === opt.selectedRange.tool) {
      const bins = opt.selectedRange.bins;
      if (bins && bins.length) return bins.some((b) => String(b) === String(xVal));
      const x = Number(xVal);
      return x >= Number(opt.selectedRange.lo) && x <= Number(opt.selectedRange.hi);
    }
    return !!(opt.selected && sid === opt.selected.tool && String(xVal) === String(opt.selected.bin));
  };

  const showRangeBand = (gi0: number, gi1: number) => {
    const a = Math.min(gi0, gi1);
    const b = Math.max(gi0, gi1);
    rangeBand.setAttribute("x", String(L + a * gW));
    rangeBand.setAttribute("width", String((b - a + 1) * gW));
    rangeBand.setAttribute("opacity", "0.16");
  };

  const paintBrush = (gi0: number, gi1: number) => {
    const a = Math.min(gi0, gi1);
    const b = Math.max(gi0, gi1);
    showRangeBand(a, b);
    for (const item of brushBars) {
      const on = item.gi >= a && item.gi <= b;
      if (on) {
        item.rect.setAttribute("stroke", SELECT);
        item.rect.setAttribute("stroke-width", "2");
        item.rect.setAttribute("stroke-dasharray", "none");
      } else if (item.hollow) {
        item.rect.setAttribute("stroke", item.color);
        item.rect.setAttribute("stroke-width", "1.6");
        item.rect.setAttribute("stroke-dasharray", "3.5 2.5");
      } else {
        item.rect.removeAttribute("stroke");
        item.rect.removeAttribute("stroke-width");
        item.rect.removeAttribute("stroke-dasharray");
      }
    }
  };

  if (opt.selectedRange && opt.xs) {
    let i0 = Infinity;
    let i1 = -Infinity;
    const bins = opt.selectedRange.bins;
    opt.xs.forEach((x, i) => {
      const on = bins && bins.length
        ? bins.some((b) => String(b) === String(x))
        : Number(x) >= Number(opt.selectedRange?.lo) && Number(x) <= Number(opt.selectedRange?.hi);
      if (on) {
        if (i < i0) i0 = i;
        if (i > i1) i1 = i;
      }
    });
    if (Number.isFinite(i0)) showRangeBand(i0, i1);
  }

  groupLabels.forEach((label, gi) => {
    const gx = L + gi * gW;
    if (opt.onRange) {
      const pad = svgEl("rect", {
        x: String(gx), y: String(T), width: String(gW), height: String(plotH), fill: "transparent",
      });
      pad.setAttribute("data-gi", String(gi));
      svg.appendChild(pad);
    }
    const ghostNotes = opt.ghost?.[gi];
    if (ghostNotes && ghostNotes.length) {
      const band = svgEl("rect", {
        x: String(gx), y: String(T), width: String(gW), height: String(plotH),
        fill: GHOST_BAND, opacity: "0.7", "pointer-events": "none",
      });
      bindTip(band, "Δ = 0 · correct vs sim on this edge", ghostNotes.map((g) => [g.name, `${g.count} correct`]));
      svg.appendChild(band);
    }
    const labText = opt.xLabel ? opt.xLabel(label, gi) : label;
    if (labText) {
      const cx = gx + gW / 2;
      const cy = T + plotH + 12;
      const xLab = svgEl("text", {
        x: String(cx), y: String(cy), fill: INK,
        "font-size": String(xTickSize), "text-anchor": "end",
        "font-family": "ui-sans-serif, system-ui, sans-serif",
        transform: `rotate(-45 ${cx} ${cy})`,
      });
      xLab.textContent = labText;
      svg.appendChild(xLab);
    }

    stackIds.forEach((sid, si) => {
      const members = series.filter((s) => stackOf(s) === sid);
      const x = opt.single
        ? gx + (gW - barW) / 2
        : gx + (gW - inner) / 2 + si * (barW + gap);
      const ghost = opt.ghost?.[gi]?.[si];
      if (ghost) {
        const stub = 12;
        const picked = barPicked(ghost.name, 0);
        const rect = svgEl("rect", {
          x: String(x), y: String(T + plotH - stub), width: String(barW), height: String(stub),
          fill: "none", stroke: picked ? SELECT : ghost.color,
          "stroke-width": picked ? "2" : "1.2",
          "stroke-dasharray": picked ? "none" : "2.5 2", rx: "2", ry: "2",
        });
        rect.setAttribute("data-series", ghost.name);
        rect.setAttribute("data-gi", String(gi));
        if (opt.onBar || opt.onRange) rect.setAttribute("class", "clickable");
        if (opt.onBar && !opt.onRange) {
          rect.addEventListener("click", () => {
            opt.onBar?.({ group: groupLabels[gi] ?? "", series: ghost.name, gi, xZero: true });
          });
        }
        bindTip(rect, "Δ = 0 · correct vs sim on this edge", (opt.ghost?.[gi] ?? []).map((g) => [g.name, `${g.count} correct`]));
        svg.appendChild(rect);
      }
      let acc = 0;
      const total = members.reduce((sum, s) => {
        const v = s.values[gi];
        return sum + (v != null && Number.isFinite(v) ? v : 0);
      }, 0);
      for (const s of members) {
        const v = s.values[gi];
        if (v == null || !Number.isFinite(v) || v <= 0) continue;
        acc += v;
        const h = plotH * (v / yMax);
        const y = T + plotH - plotH * (acc / yMax);
        const rect = svgEl("rect", {
          x: String(x), y: String(y), width: String(barW), height: String(Math.max(h, 0)),
          fill: s.hollow ? "none" : ((s.colors && s.colors[gi]) || s.color),
          rx: members.length === 1 ? "2" : "0",
          ry: members.length === 1 ? "2" : "0",
        });
        if (s.hollow) {
          rect.setAttribute("stroke", s.color);
          rect.setAttribute("stroke-width", "1.6");
          rect.setAttribute("stroke-dasharray", "3.5 2.5");
        }
        const xVal = opt.xs ? opt.xs[gi] : null;
        if (barPicked(sid, xVal)) {
          rect.setAttribute("stroke", SELECT);
          rect.setAttribute("stroke-width", "2");
        }
        brushBars.push({ gi, rect, hollow: !!s.hollow, color: s.color });
        rect.setAttribute("data-series", sid);
        rect.setAttribute("data-gi", String(gi));
        if (opt.onBar || opt.onRange) rect.setAttribute("class", "clickable");
        if (opt.onBar && !opt.onRange) {
          rect.addEventListener("click", () => {
            opt.onBar?.({
              group: groupLabels[gi] ?? "", series: sid, kind: s.kind || sid,
              value: total, gi, si,
            });
          });
        }
        const tipBodySrc = opt.tipAll ? series : members;
        const tipBody: [string, string][] = tipBodySrc.map((ss) => {
          const vv = ss.values[gi];
          return [ss.name, vv == null ? "—" : opt.barFmt(vv)];
        });
        if (!opt.tipAll && members.length > 1) tipBody.push(["total", opt.barFmt(total)]);
        bindTip(rect, groupLabels[gi] ?? "", tipBody);
        svg.appendChild(rect);
        if (s.mark && v > 0 && h > 8) {
          const sl = svgEl("text", {
            x: String(x + barW / 2), y: String(y + h / 2 + 4),
            fill: INK, "font-size": "10", "text-anchor": "middle",
            "font-family": "ui-sans-serif, system-ui, sans-serif",
            "pointer-events": "none",
          });
          sl.textContent = opt.barFmt(v);
          svg.appendChild(sl);
        }
      }
      const hTot = plotH * (total / yMax);
      if (!opt.noBarLabels && hTot > 14 && total > 0) {
        const cx = x + barW / 2;
        const cy = T + plotH - hTot - (rotateLabs ? 4 : 7);
        const tl = svgEl("text", {
          x: String(cx), y: String(cy),
          fill: members.some((s) => s.hollow) ? MUTED : INK,
          "font-size": rotateLabs ? "10" : "11",
          "text-anchor": rotateLabs ? "start" : "middle",
          "font-family": "ui-sans-serif, system-ui, sans-serif",
          "pointer-events": "none",
        });
        if (rotateLabs) tl.setAttribute("transform", `rotate(-45 ${cx} ${cy})`);
        tl.textContent = opt.barFmt(total);
        svg.appendChild(tl);
      }
    });

    if (ghostNotes && ghostNotes.length) {
      const cx = gx + gW / 2;
      const head = svgEl("text", {
        x: String(cx), y: String(T + 12), fill: MUTED,
        "font-size": "10", "text-anchor": "middle",
        "font-family": "ui-sans-serif, system-ui, sans-serif",
      });
      head.textContent = "correct";
      svg.appendChild(head);
      ghostNotes.forEach((g, i) => {
        const tl = svgEl("text", {
          x: String(cx), y: String(T + 26 + i * 13), fill: g.color,
          "font-size": "12", "text-anchor": "middle",
          "font-family": "ui-sans-serif, system-ui, sans-serif",
        });
        tl.textContent = String(g.count);
        svg.appendChild(tl);
      });
    }
  });

  if (opt.onRange) {
    svg.setAttribute("data-brush", "1");
    let drag0: { gi: number; id: number; series: string | null } | null = null;
    const groupIndexFromEvent = (ev: PointerEvent, clamp: boolean) => {
      const ctm = svg.getScreenCTM();
      if (!ctm) return null;
      const pt = svg.createSVGPoint();
      pt.x = ev.clientX;
      pt.y = ev.clientY;
      const loc = pt.matrixTransform(ctm.inverse());
      let gi = Math.floor((loc.x - L) / gW);
      if (clamp) gi = Math.max(0, Math.min(nG - 1, gi));
      else if (gi < 0 || gi >= nG) return null;
      return gi;
    };
    svg.addEventListener("pointerdown", (ev) => {
      if (ev.button !== 0) return;
      const gi = groupIndexFromEvent(ev, false);
      if (gi == null) return;
      const target = ev.target as Element | null;
      const seriesName = target?.getAttribute?.("data-series") ?? null;
      drag0 = { gi, id: ev.pointerId, series: seriesName };
      svg.setPointerCapture(ev.pointerId);
      ev.preventDefault();
    });
    svg.addEventListener("pointermove", (ev) => {
      if (!drag0) return;
      const gi = groupIndexFromEvent(ev, true);
      if (gi == null) return;
      if (gi !== drag0.gi) paintBrush(drag0.gi, gi);
    });
    svg.addEventListener("pointerup", (ev) => {
      if (!drag0) return;
      const g0 = drag0.gi;
      const seriesName = drag0.series;
      const g1 = groupIndexFromEvent(ev, true);
      drag0 = null;
      if (g1 == null) return;
      if (g1 !== g0) {
        opt.onRange?.({ gi0: g0, gi1: g1, series: seriesName });
        return;
      }
      opt.onBar?.({
        group: groupLabels[g1] ?? "", series: seriesName, gi: g1, shift: ev.shiftKey,
      });
    });
    svg.addEventListener("pointercancel", () => {
      drag0 = null;
    });
  }

  return svg;
}

export type LinePoint = { x: number; y: number | null };

export type LineSeries = {
  name: string;
  color: string;
  points: LinePoint[];
};

export type LineOpt = {
  xTitle?: string;
  yTitle?: string;
  yMin?: number;
  yMax?: number;
  xScale?: "linear" | "index";
  yScale?: "linear" | "log";
  yFmt: (v: number) => string;
  tip: (name: string, x: number, y: number) => [string, string][];
};

function niceStep(span: number, count: number): number {
  if (!(span > 0)) return 1;
  return niceMax(span / Math.max(count, 1));
}

function logTicks(min: number, max: number): number[] {
  if (!(min > 0) || !(max > min)) return [min];
  const out: number[] = [];
  let v = 10 ** Math.ceil(Math.log10(min) - 1e-9);
  while (v <= max * 1.001) {
    if (v >= min * 0.999) out.push(v);
    v *= 10;
  }
  return out.length ? out : [min, max];
}

function axisTicks(min: number, max: number, count: number): number[] {
  if (!(max > min)) return [min];
  const step = niceStep(max - min, count);
  const start = Math.ceil((min - step * 1e-9) / step) * step;
  const out: number[] = [];
  for (let v = start; v <= max + step * 1e-6; v += step) {
    if (v >= min - step * 1e-6) out.push(v);
  }
  return out.length ? out : [min, max];
}

export function lineChart(series: LineSeries[], opt: LineOpt): SVGSVGElement {
  const xs: number[] = [];
  const ys: number[] = [];
  for (const s of series) {
    for (const p of s.points) {
      xs.push(p.x);
      if (p.y != null && Number.isFinite(p.y)) ys.push(p.y);
    }
  }
  const xLo = xs.length ? Math.min(...xs) : 0;
  const xHi = xs.length ? Math.max(...xs) : 1;
  const yHiData = ys.length ? Math.max(...ys) : 1;
  let yMin = opt.yMin ?? 0;
  let yMax = opt.yMax ?? niceMax(Math.max(yHiData, yMin + 1));
  if (!(yMax > yMin)) yMax = yMin + 1;
  const xSeen = new Set<number>();
  const xTicks: number[] = [];
  for (const x of xs) {
    if (xSeen.has(x)) continue;
    xSeen.add(x);
    xTicks.push(x);
  }
  xTicks.sort((a, b) => a - b);
  const useIndex = opt.xScale === "index" && xTicks.length > 1;
  const xPad = xHi > xLo ? (xHi - xLo) * 0.06 : 1;
  const xMin = xLo - xPad;
  const xMax = xHi + xPad;
  const rank = new Map(xTicks.map((x, i) => [x, i]));
  const L = opt.yTitle ? 58 : 46;
  const R = 16;
  const T = 14;
  const B = opt.xTitle ? 46 : 32;
  const W = 520;
  const H = 280;
  const plotW = W - L - R;
  const plotH = H - T - B;
  const sx = (x: number) => {
    if (useIndex) {
      const i = rank.get(x) ?? 0;
      return L + (i / (xTicks.length - 1)) * plotW;
    }
    return L + ((x - xMin) / (xMax - xMin)) * plotW;
  };
  const sy = (y: number) => {
    if (opt.yScale === "log") {
      const lo = Math.log10(yMin);
      const hi = Math.log10(yMax);
      const t = (Math.log10(Math.max(y, yMin)) - lo) / (hi - lo);
      return T + (1 - t) * plotH;
    }
    return T + (1 - (y - yMin) / (yMax - yMin)) * plotH;
  };

  const svg = svgEl("svg", {
    viewBox: `0 0 ${W} ${H}`,
    role: "img",
  }) as SVGSVGElement;
  svg.appendChild(svgEl("rect", {
    x: "0", y: "0", width: String(W), height: String(H), fill: PAPER,
  }));

  const yTicks = opt.yScale === "log" ? logTicks(yMin, yMax) : axisTicks(yMin, yMax, 4);
  for (const tick of yTicks) {
    const y = sy(tick);
    svg.appendChild(svgEl("line", {
      x1: String(L), x2: String(L + plotW), y1: String(y), y2: String(y),
      stroke: GRID, "stroke-width": "1",
    }));
    const lab = svgEl("text", {
      x: String(L - 8), y: String(y + 4), fill: MUTED,
      "font-size": "11", "text-anchor": "end",
    });
    lab.textContent = opt.yFmt(tick);
    svg.appendChild(lab);
  }
  if (opt.yTitle) {
    const yl = svgEl("text", {
      x: "16", y: String(T + plotH / 2), fill: MUTED,
      "font-size": "11", "text-anchor": "middle",
      transform: `rotate(-90 16 ${T + plotH / 2})`,
    });
    yl.textContent = opt.yTitle;
    svg.appendChild(yl);
  }

  for (const tick of xTicks) {
    const x = sx(tick);
    const lab = svgEl("text", {
      x: String(x), y: String(T + plotH + 16), fill: MUTED,
      "font-size": "11", "text-anchor": "middle",
    });
    lab.textContent = Number.isInteger(tick) ? String(tick) : String(Math.round(tick * 100) / 100);
    svg.appendChild(lab);
  }
  if (opt.xTitle) {
    const xl = svgEl("text", {
      x: String(L + plotW / 2), y: String(H - 8), fill: MUTED,
      "font-size": "11", "text-anchor": "middle",
    });
    xl.textContent = opt.xTitle;
    svg.appendChild(xl);
  }
  svg.appendChild(svgEl("line", {
    x1: String(L), x2: String(L), y1: String(T), y2: String(T + plotH),
    stroke: AXIS, "stroke-width": "1",
  }));
  svg.appendChild(svgEl("line", {
    x1: String(L), x2: String(L + plotW), y1: String(T + plotH), y2: String(T + plotH),
    stroke: AXIS, "stroke-width": "1",
  }));

  for (const s of series) {
    const pts = s.points
      .filter((p): p is { x: number; y: number } => p.y != null && Number.isFinite(p.y))
      .slice()
      .sort((a, b) => a.x - b.x);
    if (pts.length >= 2) {
      const d = pts.map((p, i) => `${i === 0 ? "M" : "L"}${sx(p.x).toFixed(2)} ${sy(p.y).toFixed(2)}`).join(" ");
      svg.appendChild(svgEl("path", {
        d, fill: "none", stroke: s.color, "stroke-width": "2", "stroke-linejoin": "round",
      }));
    }
    for (const p of pts) {
      const c = svgEl("circle", {
        cx: String(sx(p.x)), cy: String(sy(p.y)), r: "3.4",
        fill: s.color, stroke: PAPER, "stroke-width": "1.2",
      });
      svg.appendChild(c);
      bindTip(c, s.name, opt.tip(s.name, p.x, p.y));
    }
  }
  return svg;
}
