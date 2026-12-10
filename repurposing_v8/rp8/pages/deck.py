#!/usr/bin/env python3
"""The slides: the whole thing in order, for reading through rather than looking up.

A slide is a fixed canvas of 1920 by 1080 scaled to whatever screen it is opened on, which is why this page does not use the shell the reading pages use:
a slide does not reflow, it scales. Arrows or the space bar move through it, `g` opens the overview grid, `f` fills the screen, and printing gives a PDF
with one slide to a page.

Every figure comes from the facts file and every sentence that tells the result from `verdict.py`, so a slide cannot drift from the tables or from the pages,
and there is no slide about earlier releases beyond the one sentence that says why the standard was written when it was: this release describes itself.
"""
from __future__ import annotations

from .shell import esc, fonts, safe_json
from .slides import build_slides

CANVAS_CSS = """
section { font-family: 'Public Sans', Arial, sans-serif; color: #14232F; }
h1, h2 { font-family: 'EB Garamond', Georgia, serif; margin: 0; }
h2 { font-size: 54px; font-weight: 600; line-height: 1.08; color: #14232F; }
h3 { font-family: 'Public Sans', Arial, sans-serif; font-size: 27px; font-weight: 700; line-height: 1.22; margin: 0; color: #14232F; }
p { margin: 0; }

.light { background: #F5F3EC; padding: 78px 112px 118px; display: flex; flex-direction: column; gap: 24px; }
.fill { flex: 1; display: flex; flex-direction: column; justify-content: center; gap: 22px; min-height: 0; }
.dark { background: #14232F; color: #F5F3EC; padding: 92px 112px 84px; display: flex; flex-direction: column; justify-content: space-between; gap: 28px; }
.dark h1 { font-size: 92px; font-weight: 600; line-height: 1.02; color: #F5F3EC; letter-spacing: -1px; }
.dark h2 { font-size: 62px; color: #F5F3EC; }
.dark .pg { color: #B9C7D1; }

.head { display: flex; flex-direction: column; gap: 10px; }
.eyebrow { font-size: 21px; font-weight: 700; letter-spacing: 2.5px; text-transform: uppercase; color: #1F6C8C; }
.eyebrow.neg { color: #A24B0B; }
.eyebrow.lt { color: #7CC4E0; }

.lead { font-size: 28px; line-height: 1.32; }
.body { font-size: 24px; line-height: 1.38; }
.sm { font-size: 21.5px; line-height: 1.38; color: #14232F; }
.strong { font-size: 25px; font-weight: 700; line-height: 1.25; }
.muted { color: #4A5865; }
.cnt { font-family: 'EB Garamond', Georgia, serif; font-size: 62px; font-weight: 700; line-height: 1; color: #1F6C8C; }

.row { display: flex; gap: 26px; }
.col { display: flex; flex-direction: column; gap: 16px; }
.f1 { flex: 1; min-width: 0; }
.grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 24px; }
.grid2 > :only-child { grid-column: 1 / -1; }
.grid3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 22px; }
.grid4 { display: grid; grid-template-columns: repeat(4, 1fr); gap: 22px; }

.card { background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 16px; padding: 24px 28px; display: flex; flex-direction: column; gap: 12px; }
.panel { background: #ECE8DC; border: 1px solid #D8D3C4; border-radius: 14px; padding: 20px 26px; }
.card.warn-left { border-left: 7px solid #A24B0B; }
.card.ok-left { border-left: 7px solid #125645; }
.card.accent-left { border-left: 7px solid #1F6C8C; }

.chip { align-self: flex-start; font-size: 19px; font-weight: 700; line-height: 1.2; padding: 6px 16px; border-radius: 999px; }
.chip.good { background: #125645; color: #F5F3EC; }
.chip.fair { background: #D6E6EE; color: #14232F; }
.chip.thin { background: #E8E3D4; color: #14232F; }
.chip.stop { background: #A24B0B; color: #F5F3EC; }
/* a flag on how to read a figure is an outline, so that it is not mistaken for a verdict, which is a filled chip */
.chip.flag { background: transparent; color: #5E4200; box-shadow: inset 0 0 0 2px #5E4200; }

.blist { margin: 0; padding-left: 26px; display: flex; flex-direction: column; gap: 11px; font-size: 22px; line-height: 1.36; color: #14232F; }
.blist.sm-list { font-size: 20.5px; gap: 9px; line-height: 1.35; }

.step { display: flex; gap: 20px; align-items: center; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 14px; padding: 18px 24px;
        font-size: 22px; line-height: 1.35; }
.step .num { flex: none; width: 46px; height: 46px; border-radius: 50%; background: #1F6C8C; color: #F5F3EC; display: flex; align-items: center;
             justify-content: center; font-weight: 700; font-size: 22px; }
.lim-row { display: flex; gap: 20px; align-items: center; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-left: 7px solid #A24B0B;
           border-radius: 14px; padding: 18px 26px; font-size: 22px; line-height: 1.35; }
.lim-row .num { flex: none; width: 46px; height: 46px; border-radius: 50%; background: #A24B0B; color: #F5F3EC; display: flex; align-items: center;
                justify-content: center; font-weight: 700; font-size: 22px; }

.tbl { width: 100%; border-collapse: separate; border-spacing: 0; border: 1.5px solid #D8D3C4; border-radius: 12px; overflow: hidden;
       background: #FBFAF6; font-size: 20px; line-height: 1.3; }
.tbl th { background: #ECE8DC; color: #14232F; font-weight: 700; padding: 12px 16px; border-bottom: 2px solid #D8D3C4; text-align: left; }
.tbl td { padding: 11px 16px; border-bottom: 1px solid #D8D3C4; vertical-align: top; }
.tbl tr:last-child td { border-bottom: 0; }
.tbl .num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
.tbl.tight { font-size: 18.5px; }
.tbl.tight td { padding: 8px 14px; }

.bars { display: flex; flex-direction: column; gap: 14px; }
.bar-row { display: grid; grid-template-columns: 520px 1fr 230px; gap: 20px; align-items: center; font-size: 21px; }
.bar-track { background: #ECE8DC; border-radius: 7px; height: 26px; overflow: hidden; }
.bar-fill { display: block; height: 100%; border-radius: 7px; background: #1F6C8C; }
.bar-fill.alt { background: #A24B0B; }
.bar-val { font-variant-numeric: tabular-nums; font-weight: 700; }

/* the two pictures, at the size of a slide: the same markup as the report page, drawn with the colours of the canvas */
.tag { display: inline-flex; align-items: center; font-size: 17px; font-weight: 700; line-height: 1.2; padding: 3px 12px; border-radius: 999px; }
.tag-ok { background: #DCEEE8; color: #125645; }
.tag-soft { background: #D6E6EE; color: #14232F; }
.tag-bad { background: #F6E2DA; color: #9B2C16; }
.tag-caution { background: #F6E8C4; color: #5E4200; }
/* a flag on how to read a figure is an outline, so that it is not mistaken for what the figure says, which is a filled tag */
.tag-flag { background: transparent; color: #5E4200; box-shadow: inset 0 0 0 2px #5E4200; }
.plot-head, .plot-row { display: grid; grid-template-columns: 430px minmax(0, 1fr) 470px; gap: 6px 24px; align-items: center; font-size: 19px; }
.plot-head { font-size: 17px; line-height: 1.2; }
.plot-rows { display: grid; gap: 10px; margin-top: 8px; }
.plot-row .nm { display: flex; flex-wrap: wrap; gap: 3px 9px; align-items: center; line-height: 1.2; }
.plot-row .nm .sub { flex-basis: 100%; font-size: 16.5px; color: #4A5865; }
.plot-track { position: relative; height: 34px; background-image: linear-gradient(to right, #D8D3C4 1px, transparent 1px);
              border-left: 1px solid #D8D3C4; border-right: 1px solid #D8D3C4; border-bottom: 1px solid #D8D3C4; }
.plot-whisk { position: absolute; top: 15px; height: 3px; background: #14232F; opacity: .5; }
.plot-dot { position: absolute; top: 6px; width: 20px; height: 20px; margin-left: -10px; border-radius: 50%; border: 2.5px solid #FBFAF6; box-shadow: 0 0 0 1.5px #14232F; background: #1F6C8C; }
.plot-chance { position: absolute; top: 0; bottom: 0; width: 0; border-left: 3px dashed #4A5865; }
.plot-axis { display: grid; grid-template-columns: 430px minmax(0, 1fr) 470px; gap: 6px 24px; font-size: 16px; color: #4A5865; margin-top: 4px; }
.plot-axis .ticks { position: relative; height: 22px; }
.plot-axis .ticks span { position: absolute; top: 0; transform: translateX(-50%); white-space: nowrap; }
.plot-axis .ticks span:first-child { transform: none; }
.plot-axis .ticks span:last-child { transform: translateX(-100%); }

.funnel { display: grid; gap: 13px; margin-top: 4px; }
.funnel .row { display: grid; grid-template-columns: 560px minmax(0, 1fr) 150px; gap: 22px; align-items: center; font-size: 22px; }
.funnel .track { background: #ECE8DC; border-radius: 6px; height: 24px; overflow: hidden; }
.funnel .bar { display: block; height: 100%; border-radius: 6px; background: #1F6C8C; min-width: 4px; }
.funnel .bar.neg { background: #A24B0B; }
.funnel .val { font-variant-numeric: tabular-nums; font-weight: 650; text-align: right; }
.legend { display: flex; flex-wrap: wrap; gap: 6px 26px; font-size: 18px; color: #4A5865; margin-top: 12px; align-items: center; }
.legend i { display: inline-block; width: 15px; height: 15px; border-radius: 50%; background: #1F6C8C; margin-right: 7px; vertical-align: -2px; }
.legend i.line { border-radius: 0; width: 0; height: 18px; background: none; border-left: 3px dashed #4A5865; margin-right: 10px; vertical-align: -4px; }

.dcard { background: #1E3342; border: 1.5px solid #35505F; border-radius: 16px; padding: 24px 28px; display: flex; flex-direction: column; gap: 12px; }
.dcnt { font-family: 'EB Garamond', Georgia, serif; font-size: 54px; font-weight: 700; line-height: 1; color: #7CC4E0; }
.dtxt { font-size: 24px; line-height: 1.3; color: #F5F3EC; }
.dcap { font-size: 20.5px; line-height: 1.35; color: #DCEAF0; }
.cover-foot { border-top: 1px solid #35505F; padding-top: 18px; font-size: 20px; color: #DCEAF0; }
.cover-foot .credit { margin-top: 10px; }
.cover-foot a { color: #7CC4E0; font-weight: 700; text-underline-offset: 3px; }
.cta { display: inline-block; padding: 16px 28px; border-radius: 999px; background: #7CC4E0; color: #101C25; font-size: 22px; font-weight: 700; text-decoration: none; }
.cta.sec { background: #1E3342; color: #F5F3EC; border: 1.5px solid #7CC4E0; }

.src { position: absolute; left: 112px; bottom: 42px; width: 1520px; font-size: 19.5px; line-height: 1.25; color: #4A5865; }
.pg { position: absolute; right: 112px; bottom: 42px; width: 120px; font-size: 21px; font-weight: 600; line-height: 1.25; text-align: right; color: #4A5865; }
.pg::after { content: attr(data-n); }

/* ------------------------------------------------------------------------------------------------ the pictures a slide is built from */
.ic { width: 56px; height: 56px; flex: none; fill: none; stroke: currentColor; stroke-width: 2.4; stroke-linecap: round; stroke-linejoin: round; }
.ic.lg { width: 96px; height: 96px; stroke-width: 2.1; }
.cap { font-size: 27px; line-height: 1.36; color: #14232F; max-width: 1580px; }
.cap.muted { color: #3C4A56; font-size: 25px; }
.say { font-size: 22px; line-height: 1.3; color: #4A5865; }

.flow { display: flex; align-items: stretch; gap: 0; }
.flow.apart { gap: 24px; }
.flow .join { flex: none; width: 76px; display: flex; align-items: center; justify-content: center; color: #1F6C8C; }
.flow .join .ic { width: 50px; height: 50px; }
.node { flex: 1; min-width: 0; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 20px; padding: 24px 22px; display: flex; flex-direction: column;
        align-items: center; justify-content: center; gap: 10px; text-align: center; color: #1F6C8C; }
.node b { font-size: 29px; line-height: 1.16; color: #14232F; }
.node .fig { font-family: 'EB Garamond', Georgia, serif; font-size: 84px; font-weight: 700; line-height: 1; color: #1F6C8C; }
.node.warm, .node.warm .fig { color: #A24B0B; }

.mock { background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 16px; padding: 24px 28px; display: flex; flex-direction: column; gap: 14px; }
.mock-h { display: flex; align-items: center; gap: 14px; flex-wrap: wrap; font-size: 29px; }
.mock .rank { display: inline-flex; align-items: center; justify-content: center; min-width: 42px; height: 36px; border-radius: 8px; background: #ECE8DC; font-weight: 700; font-size: 22px; }
.mock-p { display: flex; align-items: center; gap: 12px; flex-wrap: wrap; font-size: 23px; color: #4A5865; }
.mock-w { font-size: 23px; color: #4A5865; }
.not { display: flex; align-items: center; gap: 18px; font-size: 27px; line-height: 1.3; }
.not .ic { color: #A24B0B; width: 46px; height: 46px; }

.mx { display: grid; grid-template-columns: minmax(0, 1fr) 380px 380px; column-gap: 28px; align-items: center; }
.mx .h { font-size: 20px; font-weight: 700; color: #4A5865; padding-bottom: 8px; }
.mx .cell { display: flex; align-items: center; gap: 14px; padding: 6px 0; min-height: 50px; border-top: 1px solid #D8D3C4; }
.mx .cell.name b { font-size: 23px; line-height: 1.15; }
.mx .kind { font-size: 17px; font-weight: 600; color: #4A5865; background: #ECE8DC; border-radius: 6px; padding: 2px 10px; white-space: nowrap; }
.mx .tag { font-size: 18px; padding: 4px 13px; }
.tilegrid { display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 18px; }
.tilegrid.five { grid-template-columns: repeat(5, minmax(0, 1fr)); gap: 18px; }
.tilegrid.two { grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 22px; }
.tilegrid.three { grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 22px; }
.tile { background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 16px; padding: 16px 20px; display: flex; flex-direction: column; gap: 6px; min-width: 0; }
.tile b { font-size: 22.5px; line-height: 1.2; }
.tile .say { font-size: 17.5px; }
.tile .trk { display: flex; align-items: center; gap: 10px; font-size: 17.5px; color: #4A5865; flex-wrap: wrap; }
.tile .trk > span { min-width: 92px; }
.tile.note { grid-column: span 3; background: transparent; border: 0; justify-content: center; }
.tile.lim { flex-direction: row; align-items: center; gap: 24px; padding: 24px 28px; font-size: 26px; line-height: 1.3; }
.tile.lim .ic { color: #A24B0B; width: 68px; height: 68px; }
.tile.src-t { gap: 10px; padding: 22px 24px; }
.tile.src-t b { font-size: 26px; line-height: 1.15; }
.tile.src-t .say { font-size: 20px; }
.tile.hpo { padding: 24px 28px; }
.tile.hpo .say { font-size: 21px; }

.band { display: flex; align-items: center; gap: 22px; border-radius: 16px; padding: 18px 26px; border: 1.5px solid #D8D3C4; border-left-width: 10px; background: #FBFAF6; font-size: 26px; line-height: 1.25; }
.band .bn { flex: none; width: 46px; height: 46px; border-radius: 50%; background: #14232F; color: #F5F3EC; display: flex; align-items: center; justify-content: center; font-weight: 700; font-size: 23px; }
.band .ic { width: 52px; height: 52px; }
.band b { display: block; font-size: 30px; }
.band .say { display: block; font-size: 24px; margin-top: 3px; }
.band.ok { border-left-color: #125645; } .band.ok .ic { color: #125645; }
.band.blue { border-left-color: #1F6C8C; } .band.blue .ic { color: #1F6C8C; }
.band.grey { border-left-color: #7A8791; } .band.grey .ic { color: #5A6872; }
.band.amber { border-left-color: #B58105; } .band.amber .ic { color: #8A6200; }
.band.rust { border-left-color: #A24B0B; } .band.rust .ic { color: #A24B0B; }

.tl { display: flex; position: relative; padding-top: 6px; }
.tl::before { content: ""; position: absolute; left: 7%; right: 7%; top: 56px; height: 4px; background: #D8D3C4; border-radius: 2px; }
.ev { flex: 1; display: flex; flex-direction: column; align-items: center; gap: 12px; text-align: center; position: relative; padding: 0 10px; }
.ev .dot { width: 100px; height: 100px; border-radius: 50%; background: #FBFAF6; border: 4px solid #1F6C8C; display: flex; align-items: center; justify-content: center; color: #1F6C8C; position: relative; z-index: 1; }
.ev .dot .ic { width: 52px; height: 52px; }
.ev.warm .dot { border-color: #A24B0B; color: #A24B0B; }
.ev.good .dot { border-color: #125645; color: #125645; }
.ev b { font-size: 26px; line-height: 1.2; }
.ev .say { font-size: 22px; }

.listcard { gap: 8px; align-items: flex-start; color: #1F6C8C; }
.listcard h3 { color: #14232F; font-size: 29px; }
.listcard .figs { font-family: 'EB Garamond', Georgia, serif; font-size: 54px; font-weight: 700; color: #14232F; line-height: 1; }
.listcard .says { font-size: 21px; line-height: 1.3; color: #4A5865; }
.listcard .made { font-size: 20px; line-height: 1.3; color: #14232F; min-height: 52px; }
.listcard .ln { display: flex; flex-direction: column; gap: 6px; align-items: flex-start; font-size: 22px; color: #14232F; margin-top: 8px; }
.listcard .ln .tn { color: #4A5865; font-weight: 600; font-size: 20px; }
.card.q { gap: 16px; color: #1F6C8C; }
.card.q h3 { font-size: 36px; line-height: 1.2; color: #14232F; }
.card.q .body { font-size: 28px; color: #14232F; }

.keyrows { display: grid; gap: 22px; }
.keyrow { display: grid; grid-template-columns: 420px 400px minmax(0, 1fr); gap: 30px; align-items: center; }
.keyrow .tag { font-size: 22px; padding: 6px 18px; justify-self: start; }
.keyrow .km { font-size: 25px; line-height: 1.3; }
.plot-track.key { width: 420px; height: 46px; }
.plot-track.key .plot-whisk { top: 21px; }
.plot-track.key .plot-dot { top: 12px; }

.pictcard { align-items: center; gap: 18px; padding: 26px; }
.pictcard .cap { font-size: 24px; text-align: center; max-width: 620px; }
.pict { display: grid; }
.pict i { display: block; width: 12px; height: 12px; background: #DDD8C9; border-radius: 3px; }
.pict i.hit { background: #1F6C8C; box-shadow: 0 0 0 2.5px #FBFAF6, 0 0 0 5px #1F6C8C; transform: scale(1.35); position: relative; z-index: 1; }
.statcol { flex: 0 0 330px; display: flex; flex-direction: column; justify-content: center; align-items: flex-start; gap: 22px; }
.stat { display: flex; flex-direction: column; gap: 6px; }
.stat .big { font-family: 'EB Garamond', Georgia, serif; font-size: 64px; font-weight: 700; line-height: 1; color: #14232F; }
.stat.good .big { color: #125645; }
.stat .small { font-size: 22px; line-height: 1.3; color: #4A5865; }
.statrow { display: flex; gap: 22px; }
.statrow .stat { flex: 1; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 16px; padding: 18px 24px; min-width: 0; }
.statrow.tight { gap: 12px; }
.statrow.tight .stat { padding: 8px 12px; background: transparent; border: 0; }
.statrow.tight .stat .big { font-size: 46px; }

.sqrow, .slots { display: flex; gap: var(--gp); flex-wrap: nowrap; }
.sq { flex: none; width: var(--sq); height: var(--sq); border-radius: 8px; background: #DDD8C9; }
.sq.on { background: #1F6C8C; }
.sq.on.stop { background: #A24B0B; }
.sq.gain { background: #125645; }
.sq.lost { background: #A24B0B; }
.sqkey { display: flex; flex-wrap: wrap; gap: 14px 38px; font-size: 23px; color: #4A5865; align-items: center; }
.sqkey span { display: inline-flex; align-items: center; gap: 12px; }
.sqkey .sq { --sq: 26px; border-radius: 6px; }
.slot { flex: none; width: var(--sq); height: var(--sq); border-radius: 12px; background: #E8E3D4; border: 2px solid #C7C1AE; }
.slot.swap { background: #1F6C8C; border-color: #1F6C8C; }
.rowlab { font-size: 26px; }
.rowlab b { margin-right: 10px; }
.rowlab span { color: #4A5865; }
.rowlab .tag { margin-left: 8px; font-size: 20px; padding: 4px 14px; vertical-align: 2px; }

.gauge { display: grid; grid-template-columns: 250px minmax(0, 1fr) 330px; gap: 24px; align-items: center; font-size: 26px; margin: 12px 0; }
.gtrack { position: relative; height: 34px; border-radius: 8px; background: #ECE8DC; }
.gfill { position: absolute; left: 0; top: 0; bottom: 0; border-radius: 8px; background: #A24B0B; }
.gmark { position: absolute; right: 0; top: -9px; bottom: -9px; width: 0; border-left: 4px solid #14232F; }
.gv { font-weight: 650; }

.scrow { display: grid; grid-template-columns: 430px minmax(0, 1fr) minmax(0, 1fr); gap: 22px; align-items: stretch; }
.scrow.head { font-size: 29px; align-items: end; padding: 0 4px; }
.sq-q { display: flex; align-items: center; gap: 18px; font-size: 27px; line-height: 1.25; color: #1F6C8C; }
.sq-q b { color: #14232F; }
.card.sc { gap: 8px; align-items: flex-start; }
.card.sc .strong { font-size: 27px; }
.ovl { display: grid; grid-template-columns: minmax(0, 1fr) 170px 120px; gap: 16px; align-items: center; font-size: 20px; line-height: 1.25; }
.ovl .track { background: #ECE8DC; height: 20px; border-radius: 6px; overflow: hidden; }
.ovl .bar { display: block; height: 100%; background: #A24B0B; }
.grid2 .bar-row { grid-template-columns: 300px minmax(0, 1fr) 130px; font-size: 20px; }
.dcard .ic { color: #7CC4E0; }
"""

VIEWER_CSS = """
* { box-sizing: border-box; }
html, body { margin: 0; height: 100%; background: #0C1820; overflow: hidden; font-family: 'Public Sans', system-ui, sans-serif; }
:root { --s: 1; --bar: 48px; }
#stage { position: fixed; left: 0; top: 0; right: 0; bottom: var(--bar); display: grid; place-items: center; }
.frame { display: none; position: relative; width: calc(1920px * var(--s)); height: calc(1080px * var(--s)); flex: none; }
.frame.on { display: block; }
.frame > section { position: absolute; left: 0; top: 0; width: 1920px !important; height: 1080px !important; transform: scale(var(--s));
                   transform-origin: 0 0; overflow: hidden !important; isolation: isolate; }
#bar { position: fixed; left: 0; right: 0; bottom: 0; min-height: var(--bar); background: #14232F; color: #EDEAE0; display: flex; align-items: center;
       flex-wrap: wrap; gap: 8px; padding: 4px 12px; font-size: 14px; }
#bar button, #bar select, #bar a.navlink { font: inherit; color: #EDEAE0; background: #1D303C; border: 1px solid #35505F; border-radius: 8px;
       padding: 5px 12px; min-height: 36px; min-width: 44px; display: inline-flex; align-items: center; justify-content: center; cursor: pointer;
       text-decoration: none; white-space: nowrap; }
#bar button:hover, #bar select:hover, #bar a.navlink:hover { background: #26404F; }
#bar button:focus-visible, #bar select:focus-visible, #bar a.navlink:focus-visible { outline: 2px solid #7CC4E0; outline-offset: 2px; }
#bar .sp { flex: 1; }
#bar .hint { color: #B9C7D1; font-size: 12.5px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
#count { font-variant-numeric: tabular-nums; min-width: 68px; text-align: center; }
#progress { position: fixed; left: 0; bottom: var(--bar); height: 3px; background: #7CC4E0; width: 0; }
body.grid { overflow: auto; }
body.grid #stage { position: static; display: grid; grid-template-columns: repeat(auto-fill, calc(1920px * 0.17)); gap: 18px; padding: 18px 18px 80px;
                   justify-content: center; place-items: start; }
body.grid .frame { display: block; --s: 0.17; cursor: pointer; outline: 3px solid transparent; border-radius: 4px; }
body.grid .frame.on { outline-color: #7CC4E0; }
body.grid .frame::after { content: attr(data-n); position: absolute; left: 6px; top: 4px; background: #14232F; color: #EDEAE0; font-size: 12px;
                          padding: 1px 7px; border-radius: 999px; }
body.qa #bar, body.qa #progress { display: none; }
body.qa #stage { bottom: 0; }
.sr-only { position: absolute; width: 1px; height: 1px; margin: -1px; padding: 0; overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap; border: 0; }
@media (max-width: 700px) {
  :root { --bar: 112px; }
  #bar { padding: 8px 10px; }
  #bar button, #bar select, #bar a.navlink { min-height: 44px; min-width: 44px; padding: 6px 14px; }
  #bar .hint { flex-basis: 100%; white-space: normal; }
}
@media print {
  @page { size: 1920px 1080px; margin: 0; }
  html, body { height: auto; overflow: visible; background: #fff; }
  #bar, #progress, #live { display: none !important; }
  #stage { position: static; display: block; }
  .frame, body.grid .frame { display: block !important; --s: 1 !important; width: 1920px; height: 1080px; break-after: page; page-break-after: always; outline: 0; }
  body.grid .frame::after { display: none; }
  .frame:last-child, body.grid .frame:last-child { break-after: auto; page-break-after: auto; }
}
"""

VIEWER_JS = """
(function () {
  var frames = Array.prototype.slice.call(document.querySelectorAll('.frame'));
  var N = frames.length, cur = 0, MENU = __MENU__;
  var qa = /[?&]qa/.test(location.search);
  if (qa) { document.body.classList.add('qa'); }
  var bar = document.getElementById('bar'), count = document.getElementById('count'),
      prog = document.getElementById('progress'), live = document.getElementById('live');
  function fit() {
    var bh = qa ? 0 : bar.offsetHeight;
    var s = qa ? 1 : Math.min(window.innerWidth / 1920, (window.innerHeight - bh) / 1080);
    document.documentElement.style.setProperty('--s', Math.max(0.05, s));
    document.documentElement.style.setProperty('--bar', bh + 'px');
  }
  function sectionOf(i) { var k = 0; MENU.forEach(function (m, j) { if (m[0] <= i) { k = j; } }); return k; }
  function show(i, push) {
    cur = Math.max(0, Math.min(N - 1, i));
    frames.forEach(function (f, k) { f.classList.toggle('on', k === cur); });
    count.textContent = (cur + 1) + ' / ' + N;
    prog.style.width = (100 * (cur + 1) / N) + '%';
    live.textContent = frames[cur].getAttribute('aria-label');
    document.getElementById('sections').value = String(sectionOf(cur));
    if (push !== false) { try { history.replaceState(null, '', '#' + (cur + 1)); } catch (e) { } }
    if (document.body.classList.contains('grid')) { frames[cur].scrollIntoView({ block: 'nearest' }); }
  }
  function go(d) { show(cur + d); }
  function grid(on) {
    document.body.classList.toggle('grid', on);
    if (!on) { fit(); } else { frames[cur].scrollIntoView({ block: 'center' }); }
  }
  document.addEventListener('keydown', function (e) {
    if (e.metaKey || e.ctrlKey || e.altKey) { return; }
    if (e.target && (e.target.tagName === 'SELECT' || e.target.tagName === 'INPUT')) { return; }
    var k = e.key;
    if (k === 'ArrowRight' || k === 'PageDown' || k === ' ') { e.preventDefault(); go(1); }
    else if (k === 'ArrowLeft' || k === 'PageUp' || k === 'Backspace') { e.preventDefault(); go(-1); }
    else if (k === 'Home') { show(0); }
    else if (k === 'End') { show(N - 1); }
    else if (k === 'g' || k === 'G') { grid(!document.body.classList.contains('grid')); }
    else if (k === 'Escape') { grid(false); }
    else if (k === 'f' || k === 'F') {
      if (document.fullscreenElement) { document.exitFullscreen(); }
      else if (document.documentElement.requestFullscreen) { document.documentElement.requestFullscreen(); }
    }
  });
  document.getElementById('stage').addEventListener('click', function (e) {
    var f = e.target.closest('.frame');
    if (document.body.classList.contains('grid')) { if (f) { show(frames.indexOf(f)); grid(false); } return; }
    if (e.target.closest('a, button')) { return; }
    var r = this.getBoundingClientRect();
    if (e.clientX < r.left + r.width * 0.3) { go(-1); } else { go(1); }
  });
  var tx = null;
  document.addEventListener('touchstart', function (e) { tx = e.touches[0].clientX; }, { passive: true });
  document.addEventListener('touchend', function (e) {
    if (tx == null) { return; }
    var dx = e.changedTouches[0].clientX - tx;
    if (Math.abs(dx) > 60) { go(dx < 0 ? 1 : -1); }
    tx = null;
  }, { passive: true });
  document.getElementById('prev').addEventListener('click', function () { go(-1); });
  document.getElementById('next').addEventListener('click', function () { go(1); });
  document.getElementById('gridbtn').addEventListener('click', function () { grid(!document.body.classList.contains('grid')); });
  document.getElementById('fs').addEventListener('click', function () {
    if (document.fullscreenElement) { document.exitFullscreen(); }
    else if (document.documentElement.requestFullscreen) { document.documentElement.requestFullscreen(); }
  });
  var sel = document.getElementById('sections');
  MENU.forEach(function (m, j) { var o = document.createElement('option'); o.value = String(j); o.textContent = m[1]; sel.appendChild(o); });
  sel.addEventListener('change', function () { show(MENU[+sel.value][0]); sel.blur(); });
  window.addEventListener('resize', fit);
  window.addEventListener('hashchange', function () {
    var h = location.hash.slice(1);
    var i = /^\\d+$/.test(h) ? +h - 1 : frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h);
    if (i >= 0) { show(i, false); }
  });
  var h0 = location.hash.slice(1);
  var start = /^\\d+$/.test(h0) ? +h0 - 1 : Math.max(0, frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h0));
  fit();
  show(start, false);
  if (qa) { window.__show = show; window.__n = N; }
})();
"""


def build(facts: dict) -> str:
    deck = build_slides(facts)
    frames = []
    for position, (slide_id, title, html) in enumerate(deck.slides, 1):
        numbered = html.replace('<p class="pg"></p>', f'<p class="pg" data-n="{position}"></p>')
        frames.append(
            f'<div class="frame" data-id="{esc(slide_id)}" data-n="{position}" role="group" '
            f'aria-label="Slide {position}: {esc(title)}">{numbered}</div>'
        )
    menu = [[index, name] for index, name in deck.sections]
    script = VIEWER_JS.replace("__MENU__", safe_json(menu))
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex, nofollow">
<meta name="referrer" content="no-referrer">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; font-src data:; img-src data:; base-uri 'none'; form-action 'none'">
<meta name="description" content="Slides explaining the treatment hypotheses published for every gene behind a congenital disorder of glycosylation, from what a lead is to how well each method works. For non-commercial research use only.">
<title>Treatment hypotheses for the CDG genes: the slides</title>
<style>{fonts()}</style>
<style>{CANVAS_CSS}</style>
<style>{VIEWER_CSS}</style>
</head>
<body>
<div id="stage" role="main" aria-label="Slides">
{chr(10).join(frames)}
</div>
<div id="progress"></div>
<nav aria-label="Slide controls"><div id="bar" role="toolbar" aria-label="Slide controls">
  <a class="navlink" href="index.html">Start</a>
  <a class="navlink" href="explorer.html">The genes</a>
  <button id="prev" type="button" aria-label="Previous slide">&larr;</button>
  <span id="count">1 / {len(deck.slides)}</span>
  <button id="next" type="button" aria-label="Next slide">&rarr;</button>
  <label class="sr-only" for="sections">Jump to a section</label>
  <select id="sections"></select>
  <button id="gridbtn" type="button" title="Overview grid (g)">Overview</button>
  <button id="fs" type="button" title="Full screen (f)">Full screen</button>
  <span class="sp"></span>
  <span class="hint">Arrows or space to move, g for the overview, f for full screen, print for a PDF</span>
</div></nav>
<div id="live" class="sr-only" aria-live="polite"></div>
<script>{script}</script>
</body>
</html>
"""
