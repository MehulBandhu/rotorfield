// Relative path matching on the quantised GSI display patch. Load survey.js first.
(() => {
  'use strict';
  const lab = globalThis.RFMatch;
  const { w, h, dx, values } = lab.map;
  const example = Object.freeze({route:3946,noise:51});
  const pitch = 250; // metres between sampled positions
  const biasSD = 30; // nT, one constant offset per flight

  // Reproducible independent random streams for route and measurement synthesis.
  function stream(seed, salt) {
    let state = (seed ^ salt) >>> 0;
    return () => {
      state = (state + 0x6d2b79f5) >>> 0;
      let z = Math.imul(state ^ (state >>> 15), state | 1);
      z ^= z + Math.imul(z ^ (z >>> 7), z | 61);
      return ((z ^ (z >>> 14)) >>> 0) / 4294967296;
    };
  }

  // Conditional on path shape, the valid translations form a complete rectangle.
  function bounds(offsets) {
    const x = offsets.map(p => p.x), y = offsets.map(p => p.y);
    const left = Math.ceil(-Math.min(...x)), top = Math.ceil(-Math.min(...y));
    const cols = Math.floor(w - 1 - Math.max(...x)) - left + 1;
    const rows = Math.floor(h - 1 - Math.max(...y)) - top + 1;
    if (cols < 1 || rows < 1) throw new RangeError('Path extends beyond the study area');
    return {left, top, cols, rows};
  }

  function make(n, seed) {
    if (![20, 30, 40].includes(n)) throw new RangeError('Choose 20, 30 or 40 samples');
    const random = stream(seed, 0xb73c2169);
    const tau = 2 * Math.PI;
    const az = tau * random(), phase = tau * random();
    const turn = 0.65 + 0.65 * random(), period = 16 + 16 * random();
    const sweep = (random() - 0.5) * 1.8;
    const offsets = [{x:0, y:0}];
    for (let i = 1; i < n; i++) {
      const p = offsets[i-1];
      const angle = az + turn * Math.sin(phase + tau * i / period) + sweep * i / n;
      offsets.push({x: p.x + pitch / dx * Math.cos(angle), y: p.y + pitch / dx * Math.sin(angle)});
    }
    const {left, top, cols, rows} = bounds(offsets);
    const x = left + Math.floor(random()*cols), y = top + Math.floor(random()*rows);
    const points = offsets.map(p => ({x:p.x+x, y:p.y+y}));
    return {n, seed, points, offsets, length: (n-1)*pitch};
  }

  // Grid coordinates, with y increasing down the display. Edges use the final cell.
  function sample(x, y) {
    const col = Math.min(Math.floor(x), w - 2), row = Math.min(Math.floor(y), h - 2);
    const a = x - col, b = y - row, k = row*w + col;
    return (1-b) * ((1-a)*values[k] + a*values[k+1]) +
           b * ((1-a)*values[k+w] + a*values[k+w+1]);
  }

  // PPM sensitivity case used in the 20 km study. Each reading has an
  // effective field error in nT. The voltage itself has no extra ADC noise.
  const receiver=Object.freeze({
    base:43000, gamma:.04257638543, T1:1/(1/1.5+1.5), T2:1/(1/1.2+1.5+.6),
    polarise:.420, capture:.500, fs:8192
  });
  function readField(total){
    const {fs,T1,T2,polarise,capture,gamma}=receiver;
    const theta=2*Math.PI*gamma*total/fs, decay=Math.exp(-1/(T2*fs));
    const A=1-Math.exp(-polarise/T1);
    if(theta<=0||theta>=Math.PI)throw new RangeError('Frequency out of band');
    // Fit the damped cosine recurrence to the sampled coil voltage.
    // The estimator receives the samples and a fixed T2*, never the frequency.
    const signal=new Float64Array(Math.round(fs*capture));
    for(let k=0;k<signal.length;k++)signal[k]=A*Math.exp(-k/(T2*fs))*Math.cos(theta*k);
    let numerator=0,denominator=0;
    for(let k=1;k<signal.length-1;k++){
      numerator+=signal[k]*(signal[k+1]+decay*decay*signal[k-1]);
      denominator+=signal[k]*signal[k];
    }
    return Math.acos(numerator/(2*decay*denominator))*fs/(2*Math.PI*gamma);
  }
  function synthetic(points, sigma, seed) {
    const random = stream(seed, 0x6d8a3505);
    const normal = () => Math.sqrt(-2*Math.log(1-random())) * Math.cos(2*Math.PI*random());
    const bias = biasSD * normal();
    const clean = Float64Array.from(points, p => sample(p.x, p.y));
    const observed = clean.map(b => readField(receiver.base + b + bias + sigma*normal()) - receiver.base);
    return {clean, observed, bias};
  }

  // The estimator never sees the absolute path, synthetic offset, noise draws or seed.
  // Use a uniform prior over translations and a flat prior over an unknown constant
  // offset. The residual sum of squares about its running mean is the likelihood's
  // sufficient statistic at fixed sigma. One reading alone provides no information.
  function estimate(offsets, observed, sigma) {
    const {left, top, cols, rows} = bounds(offsets);
    const starts = Array.from({length: cols*rows}, (_,j) => ({
      x:left + j%cols, y:top + Math.floor(j/cols)
    }));
    const count = starts.length;
    const mean = new Float64Array(count), log = new Float64Array(count);
    const frames = [];
    for (let i = 0; i < observed.length; i++) {
      const p = offsets[i], scale = -0.5 * (i/(i+1)) / (sigma*sigma);
      let best = 0;
      for (let j = 0; j < count; j++) {
        const start = starts[j];
        const delta = observed[i] - sample(start.x+p.x, start.y+p.y) - mean[j];
        mean[j] += delta / (i+1);
        log[j] += scale * delta * delta;
        if (log[j] > log[best]) best = j;
      }
      const weights = new Float64Array(count);
      let total = 0;
      for (let j = 0; j < count; j++) {
        weights[j] = Math.exp(log[j] - log[best]);
        total += weights[j];
      }
      const probs = Float32Array.from(weights, v => v/total);
      // Include every candidate tied at the 95% probability cutoff.
      const ranked = probs.slice().sort();
      let count95 = 0, mass95 = 0, cutoff = Infinity;
      while (count95 < count && (mass95 < 0.95 || ranked[count-1-count95] >= cutoff)) {
        cutoff = ranked[count-1-count95++];
        mass95 += cutoff;
      }
      const anchor = starts[best];
      const fitted = Float32Array.from(offsets, q => sample(anchor.x+q.x, anchor.y+q.y) + mean[best]);
      frames.push({probs, best, top:1/total, count95, mass95:Math.min(1,mass95), cutoff, fitted, offset:mean[best]});
    }
    return {starts, frames};
  }

  function acquire(route, sigma, seed) {
    if (!Number.isFinite(sigma) || sigma <= 0) throw new RangeError('Noise must be positive');
    return {...synthetic(route.points, sigma, seed),sigma};
  }
  function locate(route, recording) {
    const {observed, clean, bias, sigma} = recording;
    if(observed.length!==route.n)throw new RangeError('Recording and path lengths differ');
    const {starts, frames} = estimate(route.offsets, observed, sigma);
    // Score only after the search is finished. The first frame is an all-way tie.
    const origin = route.points[0];
    const truthIndex = starts.findIndex(p => p.x === origin.x && p.y === origin.y);
    for (const frame of frames) {
      const p = starts[frame.best];
      frame.error = dx * Math.hypot(p.x-origin.x, p.y-origin.y);
    }
    return {observed, clean, bias, frames, starts, truthIndex};
  }

  function run(route, sigma, seed) {
    return locate(route,acquire(route,sigma,seed));
  }
  Object.assign(lab, {example, make, run, acquire, locate, sample, pitch, biasSD, receiver, readField});
})();
