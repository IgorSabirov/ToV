// Finite transition model. Node.js: node transition_model.js
// Fixtures are indices; parent identity never enters the local bit transition.
function check(condition) {
    if (!condition) throw new Error("transition check failed");
}
function trajectory(mapping, queue, mode, first, rule) {
    const channels = {A: mapping[0], B: mapping[1]};
    const bits = {X: 0, Y: 0};
    const emissions = [];
    let fuel = 8;
    function pulse(role) {
        const line = channels[role];
        fuel--;
        emissions.push(line);
        bits[line] = mode === "sticky" ? 1 : 1 - bits[line];
    }
    for (const role of queue) pulse(role);
    const boundary = emissions.length;
    check(bits.X === 1 && bits.Y === 1 && fuel === 6);
    const early = {A: "A", B: "B", zero: "", both: queue}[first];
    for (const role of early) pulse(role);
    const readings = [bits.X, bits.Y];
    let resume = "";
    if (rule !== "uncut") {
        fuel -= 2;
        if (mode === "toggle") {
            for (const role of queue) {
                if (readings["XY".indexOf(channels[role])] === 1) resume += role;
            }
        } else {
            resume = {none: "", first: queue[0], second: queue[1], both: queue}[rule];
        }
        for (const role of resume) pulse(role);
    }
    const counts = {X: 0, Y: 0};
    for (const line of emissions.slice(boundary)) counts[line]++;
    check(fuel >= 0);
    return {outcome: String(counts[channels.A]) + counts[channels.B], readings, resume, fuel};
}
function run() {
    const byRule = {}, byStop = {A: 0, B: 0};
    let histories = 0, modelStops = 0;
    const stages = [
        ["sticky", ["A", "B"], ["none", "first", "second", "both"]],
        ["toggle", ["A", "B"], ["marked"]],
        ["toggle", ["zero", "both"], ["marked"]],
        ["toggle", ["both"], ["uncut"]]
    ];
    for (const [mode, firsts, rules] of stages) {
        for (let i = 0; i < 16; i++) for (const mapping of ["XY", "YX"]) {
            for (const queue of ["AB", "BA"]) for (const rule of rules) {
                const views = [];
                for (const first of firsts) {
                    const {outcome, readings, resume, fuel} = trajectory(mapping, queue, mode, first, rule);
                    const main = first === "A" || first === "B";
                    const group = [mode, main ? "main" : first, rule].join("/");
                    const bin = byRule[group] || (byRule[group] = {});
                    bin[outcome] = (bin[outcome] || 0) + 1;
                    if (mode === "toggle") {
                        check(outcome === "11" && fuel === (rule === "uncut" ? 4 : 2));
                        if (main) byStop[first]++;
                    }
                    if (main) views.push(JSON.stringify([readings, resume]));
                    histories++;
                    if (rule !== "uncut") modelStops++;
                }
                if (views.length === 2) check((views[0] === views[1]) === (mode === "sticky"));
            }
        }
    }
    check(histories === 832 && modelStops === 768 && byStop.A === 64 && byStop.B === 64);
    for (const rule of ["first", "second"]) {
        const counts = byRule["sticky/main/" + rule];
        check(counts["11"] === 64 && counts["20"] === 32 && counts["02"] === 32);
    }
    check(byRule["sticky/main/none"]["10"] === 64 && byRule["sticky/main/none"]["01"] === 64);
    check(byRule["sticky/main/both"]["21"] === 64 && byRule["sticky/main/both"]["12"] === 64);
    return {histories, modelStops, byStop, byRule};
}
console.log(JSON.stringify(run(), null, 2));
