/*
Mode-weight shading of a dispersion drawn with few chart series.

The phonon page draws one series per band and q-interval, coloured by the mean
atom-type weights of the interval (and as wide as the weight of a single visible
type). A common cell of 456 sites has 1368 bands on about 35 intervals: some
48,000 series, which keeps Highcharts busy for minutes. Here the shades are
rounded to a limited set and every interval of one shade goes into a single
series: runs of consecutive intervals of a band form one polyline, and the
polylines are separated by null points.
*/

// steps of the width when a single atom type is shown (0.25 px for the default scale)
export const WIDTH_STEPS = 32;
// most colours when several atom types are shown
export const MAX_COLORS = 64;

function hexColor(rgb) {
    return '#' + Number(rgb).toString(16).padStart(6, '0');
}

export function intervalColor(colors, visible, w0, w1) {
    /*
    the colour of the phonon page (PhononHighcharts.getWeightedColorForIndices) for
    the mean weights of the two ends of an interval, as an RGB integer
    */
    let total = 0;
    let red = 0;
    let green = 0;
    let blue = 0;
    for (let i = 0; i < visible.length; i++) {
        let t = visible[i];
        let weight = ((w0[t] || 0) + (w1[t] || 0)) / 2;
        let color = colors[t];
        red += ((color >> 16) & 255) * weight;
        green += ((color >> 8) & 255) * weight;
        blue += (color & 255) * weight;
        total += weight;
    }
    if (!(total > 0)) {
        return colors[visible[0]];
    }
    return (Math.round(red / total) << 16) | (Math.round(green / total) << 8) | Math.round(blue / total);
}

export function quantizeColor(rgb, step) {
    if (step <= 1) {
        return rgb;
    }
    let channel = (value) => Math.min(255, Math.round(value / step) * step);
    return (channel((rgb >> 16) & 255) << 16) | (channel((rgb >> 8) & 255) << 8) | channel(rgb & 255);
}

export function colorStep(codes, limit = MAX_COLORS) {
    /*
    the smallest step (1, 2, 4, ... 128) of the colour channels that leaves at most
    limit distinct colours among codes (negative codes are skipped)
    */
    let step = 1;
    for (; step < 128; step *= 2) {
        let seen = new Set();
        let fits = true;
        for (let i = 0; i < codes.length; i++) {
            if (codes[i] < 0) {
                continue;
            }
            seen.add(quantizeColor(codes[i], step));
            if (seen.size > limit) {
                fits = false;
                break;
            }
        }
        if (fits) {
            break;
        }
    }
    return step;
}

export function weightShadeBuckets(options) {
    /*
    options:
        eigenvalues[k][n], distances[k]
        segments: [start, end) ranges of q indices drawn as connected lines
        weights[k][n][t]: share of atom type t in mode n at q-point k
        visible: indices t of the atom types shown
        colors[t]: RGB integer of atom type t
        lineWidthMin, lineWidthScale: as PhononHighcharts
    returns [{ color, lineWidth, data: [[x, y] | [x, null], ...] }], one per shade
    used. An interval takes the mean weights of its two ends, as on the phonon page.
    */
    let { eigenvalues, distances, segments, weights, visible, colors } = options;
    let lineWidthMin = options.lineWidthMin;
    let lineWidthScale = options.lineWidthScale;
    if (!visible || !visible.length || !eigenvalues.length) {
        return [];
    }
    let single = visible.length === 1 ? visible[0] : null;
    let nbands = eigenvalues[0].length;

    // the shade of every interval, band by band: a colour, or a width step for a
    // single type; -1 where the weights are missing
    let codes = [];
    for (let n = 0; n < nbands; n++) {
        for (let s = 0; s < segments.length; s++) {
            for (let k = segments[s][0]; k < segments[s][1] - 1; k++) {
                let w0 = weights[k] && weights[k][n];
                let w1 = weights[k + 1] && weights[k + 1][n];
                if (!w0 || !w1) {
                    codes.push(-1);
                } else if (single !== null) {
                    let share = ((w0[single] || 0) + (w1[single] || 0)) / 2;
                    codes.push(Math.max(0, Math.min(WIDTH_STEPS, Math.round(share * WIDTH_STEPS))));
                } else {
                    codes.push(intervalColor(colors, visible, w0, w1));
                }
            }
        }
    }
    let step = single === null ? colorStep(codes) : 1;

    let buckets = new Map();
    let bucketFor = (code) => {
        let bucket = buckets.get(code);
        if (!bucket) {
            bucket = single !== null
                ? { order: code, color: hexColor(colors[single]), lineWidth: lineWidthMin + code / WIDTH_STEPS * lineWidthScale, data: [] }
                : { order: 0, color: hexColor(code), lineWidth: lineWidthMin + lineWidthScale, data: [] };
            buckets.set(code, bucket);
        }
        return bucket;
    };

    let index = 0;
    for (let n = 0; n < nbands; n++) {
        for (let s = 0; s < segments.length; s++) {
            let current = null;
            for (let k = segments[s][0]; k < segments[s][1] - 1; k++) {
                let code = codes[index++];
                if (code < 0) {
                    current = null;
                    continue;
                }
                let bucket = bucketFor(single !== null ? code : quantizeColor(code, step));
                if (bucket !== current) {
                    let data = bucket.data;
                    if (data.length) {
                        data.push([data[data.length - 1][0], null]);
                    }
                    data.push([distances[k], eigenvalues[k][n]]);
                    current = bucket;
                }
                current.data.push([distances[k + 1], eigenvalues[k + 1][n]]);
            }
        }
    }

    // a single type: the widest lines last, on top
    return Array.from(buckets.values())
        .sort((a, b) => a.order - b.order)
        .map(({ color, lineWidth, data }) => ({ color, lineWidth, data }));
}
