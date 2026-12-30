// Written for solidcorex. Apache-2.0.
// Row PF11637: a bar 40 long and 20 high whose two long walls lean the same way, `lean` from the
// top face, so the top's long edges hold a sharp wedge (`lean`, at x = 30) and a blunt one
// (180 - lean, at x = 0). Both are rounded, chamfered by a distance, or chamfered by a radius.
//
// By a radius r (scx's option) a chamfer has the edges a round of r has there: r / tan(a / 2) back
// from an edge of wedge a. At lean 60 and r 5 that is 8.660 on the sharp edge and 2.887 on the
// blunt one, where a chamfer by the distance 5 is 5 back on both.
//
// Truth, by hand: a chamfer d back from an edge of wedge a takes d^2 sin(a) / 2 off the section, a
// round r^2 (1 / tan(a / 2) - (pi - a) / 2). At lean 60, r 5: by radius 22556.624327 mm^3.

describe("leaning_bar", "A bar with both long walls leaning one way: its sharp and its blunt top edge rounded, chamfered by a distance, or chamfered by a radius");

let lean  = param("lean", 60.0, #{ min: 40.0, max: 90.0, unit: "deg" });
let r     = param("r", 5.0, #{ min: 0.5, max: 12.0, unit: "mm" });
let blend = choice("blend", "chamfer", ["none", "round", "chamfer", "chamfer_by_radius"]);
let edges = choice("edges", "both", ["both", "sharp", "blunt"]);

let c = cos_deg(lean);
let s = sin_deg(lean);
let block = box(frame([-40.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 80.0, 40.0, 20.0);
// what stands past each wall: a box on the wall's plane, 60 up and down it from the top's edge
let sharp_side = box(frame([30.0 - 60.0 * c, -10.0, 20.0 - 60.0 * s], [s, 0.0, -c], [0.0, 1.0, 0.0]), 60.0, 120.0, 100.0);
let blunt_side = box(frame([-60.0 * c, 50.0, 20.0 - 60.0 * s], [-s, 0.0, c], [0.0, -1.0, 0.0]), 60.0, 120.0, 100.0);
let body = subtract(subtract(block, sharp_side), blunt_side);
expect(body, #{ check: "clean", faces: 6, volume: [24000.0, 0.0001] });
show(body);

if blend != "none" {
    let top = face(block, "+z");
    let picked = switch edges {
        "sharp" => [between(top, sharp_side)],
        "blunt" => [between(top, blunt_side)],
        _ => [between(top, sharp_side), between(top, blunt_side)],
    };
    let wedges = switch edges { "sharp" => [lean], "blunt" => [180.0 - lean], _ => [lean, 180.0 - lean] };
    let out = switch blend {
        "round" => round(body, picked, r),
        "chamfer" => chamfer(body, picked, r),
        _ => chamfer(body, picked, r, #{ size: "radius" }),
    };
    // how far back each reaches, and what it takes off the section
    let back = 0.0;
    let off = 0.0;
    for a in wedges {
        let foot = r / tan(a * pi() / 360.0);
        let d = if blend == "chamfer" { r } else { foot };
        back += d;
        off += if blend == "round" { r * (foot - r * (pi() - a * pi() / 180.0) / 2.0) } else { d * d * sin_deg(a) / 2.0 };
    }
    // while both fit on the top; each wall is 20 / sin(lean) wide, more than any reaches
    if back < 29.9 && r / tan(lean * pi() / 360.0) < 19.9 {
        expect(out, #{ check: "clean", faces: 6 + wedges.len(), volume: [24000.0 - 40.0 * off, 0.0001] });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}

sweep("size", #{ lean: [40.0, 60.0, 75.0, 90.0], r: [0.5, 2.0, 5.0, 7.0], blend: ["round", "chamfer", "chamfer_by_radius"], edges: ["both"] });

gate(#{});
gate(#{ blend: "chamfer_by_radius" });
gate(#{ blend: "chamfer_by_radius", lean: 40.0, r: 7.0 });
