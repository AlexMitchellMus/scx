// Written for solidcorex. Apache-2.0.
// A 6 mm through cut clips the tip, separates two pieces, then clips the round end.
// Splitting the cubic at t = 1/2 adds a wall boundary at x = 30 without moving the cut.
//
// With u = 2t - 1 the outline is x = 30(1 - u^2), y = 12u(1 - u^2).
// Integrate 5 times the width 24(x/30)sqrt(1 - x/30) from x to 30 for the
// volume beyond x. Only the strip between the two sides of the tool is lost.
fn beyond(x) {
    if x <= 0.0 { return 960.0; }
    if x >= 30.0 { return 0.0; }
    let q = sqrt(1.0 - x / 30.0);
    7200.0 * q * q * q * (1.0 / 3.0 - q * q / 5.0)
}

describe("cam_slot", "Move a milling slot from the tip of a cam to its round end, with one spline wall or two");
let c = param("c", 12.0, #{ min: -8.0, max: 32.0, unit: "mm" });
let split = choice("split", "off", ["off", "on"]);
let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let control = [[0.0, 0.0], [40.0, -16.0], [40.0, 16.0], [0.0, 0.0]];
let profile = if split == "on" { bezier_loop(control, [0.5]) } else { bezier_loop(control) };
let blank = extruded(frame([0.0, 0.0, 0.0], up, across), profile, 5.0);
expect(blank, #{ check: "clean", faces: if split == "on" { 4 } else { 3 }, volume: [960.0, 0.00001] });

let tool = box(frame([c, -8.0, -1.0], up, across), 6.0, 16.0, 7.0);
let cut = subtract(blank, tool);
let pieces = if c > 0.0 && c + 6.0 < 30.0 { 2 } else { 1 };
let left = 960.0 - beyond(c) + beyond(c + 6.0);
expect(cut, #{ check: "clean", solids: pieces, volume: [left, 0.00001] });
show(cut);

// Compare all six reference cuts without making every combination a gate.
sweep("cuts", #{ c: [-8.0, -3.0, 12.0, 22.5, 27.0, 32.0], split: ["off", "on"] });

// Bracket both changes in solid count. Compare the walls and their NURBS twins
// at the same separating cut.
gate(#{ c: -3.0 });
gate(#{});
gate(#{ c: 27.0 });
gate(#{ split: "on" });
gate(#{ nurbs: "on" });
gate(#{ split: "on", nurbs: "on" });
