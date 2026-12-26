const state = {
      L: 128,
      c: 1.0,
      lambda: 1.0,
      tau: 5.0,
      noiseAmp: 0.30,
      kickAmp: 2.5,
      kickRad: 4,
      dt: 0.01,
      simTime: 0.0,
      isRunning: true,
      s: null,
      v: null,     // velocity v = ∂_t s̄
      m: null,     // active/myosin indicator
      etaMap: null,// quenched spatial disorder η_0(r̄)
      tRec: null,  // persistent first recruitment time (-1 until recruited)
      timeHistory: [],
      rgHistory: [],
      clusterHistory: [],
      widthHistory: []
    };

    const cStrain = document.getElementById('canvasStrain');
    const cMyosin = document.getElementById('canvasMyosin');
    const cTrec = document.getElementById('canvasTrec');
    let chartRg, chartCluster, chartWidth, chartInterface1D;

    function getChartTheme() {
      const isLight = document.body.classList.contains('light');
      return {
        grid: isLight ? '#e2e8f0' : '#1e293b',
        tick: isLight ? '#475569' : '#64748b'
      };
    }

    function applyChartTheme() {
      const { grid, tick } = getChartTheme();
      const charts = [chartRg, chartCluster, chartWidth, chartInterface1D];
      for (const ch of charts) {
        if (!ch) continue;
        ch.options.scales.x.grid.color = grid;
        ch.options.scales.y.grid.color = grid;
        ch.options.scales.x.ticks.color = tick;
        ch.options.scales.y.ticks.color = tick;
        if (ch.options.scales.x.title) ch.options.scales.x.title.color = tick;
        if (ch.options.scales.y.title) ch.options.scales.y.title.color = tick;
        ch.update();
      }
    }

    function toggleTheme() {
      document.body.classList.toggle('light');
      const isLight = document.body.classList.contains('light');
      document.getElementById('btnTheme').innerText = isLight ? 'Dark Mode' : 'Light Mode';
      applyChartTheme();
    }

    function initCharts() {
      const { grid, tick } = getChartTheme();
      const commonOpts = {
        responsive: true,
        maintainAspectRatio: false,
        animation: false,
        scales: {
          x: { grid: { color: grid }, ticks: { color: tick, font: { size: 9 } } },
          y: { grid: { color: grid }, ticks: { color: tick, font: { size: 9 } } }
        },
        plugins: { legend: { display: false } }
      };

      chartRg = new Chart(document.getElementById('chartRg'), {
        type: 'line',
        data: { labels: [], datasets: [{ data: [], borderColor: '#38bdf8', borderWidth: 1.5, pointRadius: 0 }] },
        options: commonOpts
      });
      chartCluster = new Chart(document.getElementById('chartCluster'), {
  	type: 'line',
  	data: { labels: [], datasets: [{ data: [], borderColor: '#a855f7', borderWidth: 1.5, pointRadius: 0 }] },
  	options: {
    	...commonOpts,
    	scales: {
      	x: { title: { display: true, text: 'R_g', color: tick }, grid: { color: grid }, ticks: { color: tick, font: { size: 9 } } },
      	y: { title: { display: true, text: 'W', color: tick }, grid: { color: grid }, ticks: { color: tick, font: { size: 9 } } }
    	}
  	}
	});
      chartWidth = new Chart(document.getElementById('chartWidth'), {
        type: 'line',
        data: { labels: [], datasets: [{ data: [], borderColor: '#f43f5e', borderWidth: 1.5, pointRadius: 0 }] },
        options: commonOpts
      });
      chartInterface1D = new Chart(document.getElementById('chartInterface1D'), {
        type: 'line',
        data: { labels: [], datasets: [{ data: [], borderColor: '#2dd4bf', borderWidth: 1.5, pointRadius: 0 }] },
        options: {
          ...commonOpts,
          scales: {
            x: { title: { display: true, text: 'θ (rad)', color: tick }, grid: { color: grid }, ticks: { color: tick } },
            y: { title: { display: true, text: 'R(θ)', color: tick }, grid: { color: grid }, ticks: { color: tick } }
          }
        }
      });
    }

    function buildQuenchedField(L) {
      const n = L * L;
      const raw = new Float64Array(n);
      for (let i = 0; i < n; i++) raw[i] = Math.random() * 2.0 - 1.0;
      const out = new Float64Array(n);
      for (let y = 0; y < L; y++) {
        for (let x = 0; x < L; x++) {
          let sum = 0, cnt = 0;
          for (let dy = -1; dy <= 1; dy++) {
            for (let dx = -1; dx <= 1; dx++) {
              const xx = Math.min(L - 1, Math.max(0, x + dx));
              const yy = Math.min(L - 1, Math.max(0, y + dy));
              sum += raw[yy * L + xx];
              cnt++;
            }
          }
          out[y * L + x] = sum / cnt;
        }
      }
      return out;
    }

    function resetSim() {
      const L = state.L;
      const n = L * L;
      state.simTime = 0.0;
      state.s = new Float64Array(n);
      state.v = new Float64Array(n);
      state.m = new Float64Array(n);
      state.tRec = new Float32Array(n).fill(-1.0);
      state.etaMap = buildQuenchedField(L);
      state.timeHistory = [];
      state.rgHistory = [];
      state.clusterHistory = [];
      state.widthHistory = [];

      const cx = Math.floor(L / 2);
      const cy = Math.floor(L / 2);
      const r2 = state.kickRad * state.kickRad;

      for (let dy = -state.kickRad; dy <= state.kickRad; dy++) {
        for (let dx = -state.kickRad; dx <= state.kickRad; dx++) {
          if (dx * dx + dy * dy <= r2) {
            const x = cx + dx, y = cy + dy;
            if (x >= 0 && x < L && y >= 0 && y < L) {
              const idx = y * L + x;
              state.s[idx] = state.kickAmp;
              state.m[idx] = 1.0;
              state.tRec[idx] = 0.0;
            }
          }
        }
      }
      renderAll();
    }

    function laplacian9pt(arr, L, x, y) {
      const xm = Math.max(0, x - 1), xp = Math.min(L - 1, x + 1);
      const ym = Math.max(0, y - 1), yp = Math.min(L - 1, y + 1);
      const c = arr[y * L + x];
      const ortho = arr[y * L + xp] + arr[y * L + xm] + arr[yp * L + x] + arr[ym * L + x];
      const diag = arr[yp * L + xp] + arr[yp * L + xm] + arr[ym * L + xp] + arr[ym * L + xm];
      return (4.0 * ortho + diag - 20.0 * c) / 6.0;
    }

    function gradSq(arr, L, x, y) {
      const xm = Math.max(0, x - 1), xp = Math.min(L - 1, x + 1);
      const ym = Math.max(0, y - 1), yp = Math.min(L - 1, y + 1);
      const dx = (arr[y * L + xp] - arr[y * L + xm]) * 0.5;
      const dy = (arr[yp * L + x] - arr[ym * L + x]) * 0.5;
      return dx * dx + dy * dy;
    }

    // Integrates: ∂_t² s̄ + (1/τ) ∂_t s̄ = c² ∇² s̄ + λ |∇s̄|² + η(r̄, s̄)
    function stepPDE() {
      const { L, c, lambda, tau, noiseAmp, dt, s, v, m, etaMap, tRec } = state;
      const n = L * L;
      const nextS = new Float64Array(n);
      const nextV = new Float64Array(n);
      const nextM = new Float64Array(n);
      const nextTime = state.simTime + dt;
      const invTau = 1.0 / Math.max(tau, 1e-3);

      for (let y = 0; y < L; y++) {
        for (let x = 0; x < L; x++) {
          const idx = y * L + x;
          const lap = laplacian9pt(s, L, x, y);
          const g2 = gradSq(s, L, x, y);

          // Quenched spatial noise modulated near front/active region
          const activeWeight = Math.exp(-Math.pow((s[idx] - 1.0) / 1.5, 2));
          const eta = noiseAmp * etaMap[idx];
		  
	

		  // Multiplicative spatial drive: [1 + eta_0(x,y)] * (c^2 * lapS + lambda * g2)
		  const spatialDrive = (1.0 + eta) * (c * c * lap + lambda * g2) - (1.0 / Math.max(tau, 1e-3))*(1.0 / Math.max(tau, 1e-3))*s[idx];

		  // Damped wave acceleration
		  const acc = spatialDrive - (1.0 / Math.max(tau, 1e-3)) * v[idx];

          
          const vNew = Math.max(-25.0, Math.min(25.0, v[idx] + acc * dt));
          const sNew = Math.max(-10.0, Math.min(10.0, s[idx] + vNew * dt));

          nextV[idx] = vNew;
          nextS[idx] = sNew;

          const active = sNew >= 1.0 ? 1.0 : 0.0;
          nextM[idx] = active;
          if (tRec[idx] < 0 && active > 0.5) {
            tRec[idx] = nextTime;
          }
        }
      }

      state.s = nextS;
      state.v = nextV;
      state.m = nextM;
      state.simTime = nextTime;
    }

    function computeMetrics() {
      const { L, m, tRec } = state;
      const cx = L / 2, cy = L / 2;
      let nRec = 0, sumX = 0, sumY = 0;

      for (let y = 0; y < L; y++) {
        for (let x = 0; x < L; x++) {
          const idx = y * L + x;
          if (tRec[idx] >= 0 || m[idx] > 0.5) {
            nRec++;
            sumX += x;
            sumY += y;
          }
        }
      }
      if (nRec === 0) return { rg: 0, nRec: 0, width: 0, thetaArr: [], rThetaArr: [] };

      const meanX = sumX / nRec, meanY = sumY / nRec;
      let sumR2 = 0;
      for (let y = 0; y < L; y++) {
        for (let x = 0; x < L; x++) {
          const idx = y * L + x;
          if (tRec[idx] >= 0 || m[idx] > 0.5) {
            const dx = x - meanX, dy = y - meanY;
            sumR2 += dx * dx + dy * dy;
          }
        }
      }
      const rg = Math.sqrt(sumR2 / nRec);

      const numBins = 256;
      const maxRInBin = new Float64Array(numBins).fill(0);
      for (let y = 0; y < L; y++) {
        for (let x = 0; x < L; x++) {
          const idx = y * L + x;
          if (tRec[idx] >= 0 || m[idx] > 0.5) {
            const dx = x - cx, dy = y - cy;
            const r = Math.hypot(dx, dy);
            let angle = Math.atan2(dy, dx);
            if (angle < 0) angle += 2 * Math.PI;
            const bin = Math.min(numBins - 1, Math.floor((angle / (2 * Math.PI)) * numBins));
            if (r > maxRInBin[bin]) maxRInBin[bin] = r;
          }
        }
      }

      let sumR = 0;
      for (let b = 0; b < numBins; b++) sumR += maxRInBin[b];
      const meanR = sumR / numBins;
      let sumVar = 0;
      for (let b = 0; b < numBins; b++) sumVar += (maxRInBin[b] - meanR) ** 2;
      const width = Math.sqrt(sumVar / numBins);

      return {
        rg,
        nRec,
        width,
        thetaArr: Array.from({ length: numBins }, (_, i) => ((i / numBins) * 2 * Math.PI).toFixed(2)),
        rThetaArr: Array.from(maxRInBin)
      };
    }

    function renderFields() {
      const { L, s, m, tRec } = state;
      const n = L * L;
      let meanAbsS = 1e-4, maxM = 1e-4, maxTrec = 1.0;

      for (let i = 0; i < n; i++) {
        const absS = Math.abs(s[i]);
        if (absS > meanAbsS) meanAbsS = absS;
        if (m[i] > maxM) maxM = m[i];
        if (tRec[i] > maxTrec) maxTrec = tRec[i];
      }
	  


      document.getElementById('statMaxS').innerText = meanAbsS.toFixed(2);
      document.getElementById('statMaxM').innerText = maxM.toFixed(2);
      document.getElementById('statTime').innerText = state.simTime.toFixed(2);

      function drawBuffer(canvas, colorFn) {
        canvas.width = L;
        canvas.height = L;
        const ctx = canvas.getContext('2d');
        const img = ctx.createImageData(L, L);
        for (let i = 0; i < n; i++) {
          const [r, g, b] = colorFn(i);
          const p = i * 4;
          img.data[p] = r; img.data[p + 1] = g; img.data[p + 2] = b; img.data[p + 3] = 255;
        }
        ctx.putImageData(img, 0, 0);
      }

      //drawBuffer(cStrain, (i) => {
      //  const u = s[i] / meanAbsS;
      //  if (u >= 0) return [Math.floor(239 * u), Math.floor(68 * u), Math.floor(68 * u)];
      //  const k = Math.abs(u);
      //  return [Math.floor(15 * (1 - k)), Math.floor(130 * k), Math.floor(246 * k)];
      //});
	  
	  const lerp = (a, b, t) => Math.round(a + (b - a) * t);

      // cStrain: coolwarm approximation (Moreland 2009)
      drawBuffer(cStrain, (i) => {
        const u = s[i] / meanAbsS; // in [-1, 1]
        if (u >= 0) {
          // Neutral gray [221, 221, 221] -> warm red [180, 4, 38]
          return [lerp(221, 180, u), lerp(221, 4, u), lerp(221, 38, u)];
        }
        const t = -u; // flip negative u to [0, 1]
        // Neutral gray [221, 221, 221] -> cool blue [59, 76, 192]
        return [lerp(221, 59, t), lerp(221, 76, t), lerp(221, 192, t)];
      });

      drawBuffer(cMyosin, (i) => {
        const mv = m[i] / maxM;
        return [Math.floor(15 + 240 * mv), Math.floor(23 + 175 * mv), Math.floor(42 + 200 * (1 - mv))];
      });

      //drawBuffer(cTrec, (i) => {
        //const tr = tRec[i];
        //if (tr >= 0) {
         // const u = Math.min(1.0, tr / maxTrec);
        //  return [Math.floor(250 * (1 - 0.65 * u)), Math.floor(195 * Math.pow(1 - u, 1.3) + 55 * u), Math.floor(65 + 190 * u)];
        //}
       // return [15, 23, 42];
      //});
	  // cTrec: Matplotlib's analytic rainbow formula
      drawBuffer(cTrec, (i) => {
        const tr = tRec[i];
        if (tr >= 0) {
          const u = Math.min(1.0, tr / maxTrec);
          const r = Math.min(1.0, Math.abs(2.0 * u - 0.5));
          const g = Math.sin(Math.PI * u);
          const b = Math.cos(0.5 * Math.PI * u);
          return [Math.round(255 * r), Math.round(255 * g), Math.round(255 * b)];
        }
        return [15, 23, 42]; // unrecruited sites stay dark slate
      });
    }

    function renderAll() {
      renderFields();
      const metrics = computeMetrics();
      if (state.simTime > 20) {
        state.timeHistory.push(state.simTime.toFixed(1));
        state.rgHistory.push(metrics.rg.toFixed(2));
        state.clusterHistory.push(metrics.nRec);
        state.widthHistory.push(metrics.width.toFixed(2));
        if (state.timeHistory.length > 600) {
          state.timeHistory.shift(); state.rgHistory.shift(); state.clusterHistory.shift(); state.widthHistory.shift();
        }
        chartRg.data.labels = state.timeHistory; chartRg.data.datasets[0].data = state.rgHistory; chartRg.update();
        // Map W(t) on y-axis against Rg(t) on x-axis
        chartCluster.data.labels = state.rgHistory; chartCluster.data.datasets[0].data = state.widthHistory; chartCluster.update();
        chartWidth.data.labels = state.timeHistory; chartWidth.data.datasets[0].data = state.widthHistory; chartWidth.update();
        chartInterface1D.data.labels = metrics.thetaArr; chartInterface1D.data.datasets[0].data = metrics.rThetaArr; chartInterface1D.update();
      }
    }

    function togglePlay() {
      state.isRunning = !state.isRunning;
      document.getElementById('btnPlay').innerText = state.isRunning ? 'Pause' : 'Resume';
    }

    function bindSlider(id, key, fmt = (v) => v.toFixed(2)) {
      const el = document.getElementById('input' + id);
      const lbl = document.getElementById('lbl' + id);
      el.addEventListener('input', (e) => {
        state[key] = parseFloat(e.target.value);
        lbl.innerText = fmt(state[key]);
      });
    }

    bindSlider('C', 'c');
    bindSlider('Lambda', 'lambda');
    bindSlider('Tau', 'tau');
    bindSlider('Noise', 'noiseAmp');
    bindSlider('KickAmp', 'kickAmp');
    bindSlider('KickRad', 'kickRad', (v) => `${v} px`);

    document.getElementById('inputL').addEventListener('change', (e) => {
      state.L = parseInt(e.target.value);
      document.getElementById('lblL').innerText = `${state.L} × ${state.L}`;
      resetSim();
    });

    function loop() {
      if (state.isRunning) {
        for (let s = 0; s < 10; s++) stepPDE();
        renderAll();
      }
      requestAnimationFrame(loop);
    }

    window.onload = function() {
      initCharts();
      resetSim();
      requestAnimationFrame(loop);
    };