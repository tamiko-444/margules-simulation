// Parámetros y Estado del Simulador
let state = {
    selectedSystem: 'acetone-methanol',
    comp1: 'Acetona (1)',
    comp2: 'Metanol (2)',
    // Componente 1 Antoine (Acetona)
    A1: 14.3145, B1: 2756.22, C1: 228.06,
    // Componente 2 Antoine (Metanol)
    A2: 16.5785, B2: 3638.27, C2: 239.5,
    // Parámetros de Margules
    A12: 0.2634,
    A21: 0.2798,
    // Presión
    P: 101.325, // kPa (1 atm)
    pressureUnit: 'kPa',
    // Fracción molar actual de análisis
    x1: 0.40,
    // Datos calculados para la curva
    vleData: []
};

// Bases de datos de sistemas preconfigurados
const preconfiguredSystems = {
    'acetone-methanol': {
        name: 'Acetona (1) / Metanol (2)',
        comp1: 'Acetona (1)',
        comp2: 'Metanol (2)',
        A1: 14.3145, B1: 2756.22, C1: 228.06,
        A2: 16.5785, B2: 3638.27, C2: 239.5,
        A12: 0.2634, A21: 0.2798
    },
    'benzene-toluene': {
        name: 'Benceno (1) / Tolueno (2) (Ideal)',
        comp1: 'Benceno (1)',
        comp2: 'Tolueno (2)',
        A1: 13.7819, B1: 2726.81, C1: 217.57,
        A2: 13.9320, B2: 3056.96, C2: 217.625,
        A12: 0.0, A21: 0.0
    },
    'ethanol-water': {
        name: 'Etanol (1) / Agua (2) (Azeótropo)',
        comp1: 'Etanol (1)',
        comp2: 'Agua (2)',
        A1: 16.8792, B1: 3803.98, C1: 232.22,
        A2: 16.3872, B2: 3885.70, C2: 230.17,
        A12: 1.62, A21: 0.88 // Parámetros aproximados a 1 atm
    },
    'chloroform-acetone': {
        name: 'Cloroformo (1) / Acetona (2) (Desv. Negativa)',
        comp1: 'Cloroformo (1)',
        comp2: 'Acetona (2)',
        A1: 13.7324, B1: 2548.74, C1: 208.43,
        A2: 14.3145, B2: 2756.22, C2: 228.06,
        A12: -0.63, A21: -0.42 // Desviación negativa (puentes de hidrógeno)
    },
    'custom': {
        name: 'Sistema Personalizado',
        comp1: 'Componente 1',
        comp2: 'Componente 2',
        A1: 14.0, B1: 2700.0, C1: 220.0,
        A2: 15.0, B2: 3200.0, C2: 230.0,
        A12: 0.5, A21: 0.5
    }
};

// Conversiones de presión
const P_CONVERSIONS = {
    'kPa': { toKpa: p => p, fromKpa: p => p },
    'atm': { toKpa: p => p * 101.325, fromKpa: p => p / 101.325 },
    'mmHg': { toKpa: p => p * 0.133322, fromKpa: p => p / 0.133322 },
    'bar': { toKpa: p => p * 100.0, fromKpa: p => p / 100.0 }
};

// Elementos de Gráficas (Chart.js)
let txyChart = null;
let xyChart = null;
let gammaChart = null;

// Ecuaciones Termodinámicas
function getPsat(T, A, B, C) {
    // ln Psat(kPa) = A - B/(T(C) + C)
    return Math.exp(A - B / (T + C));
}

function getTsat(P_kpa, A, B, C) {
    // ln P = A - B/(T + C) => T = B / (A - ln P) - C
    const lnP = Math.log(P_kpa);
    return B / (A - lnP) - C;
}

function getGamma(x1, A12, A21) {
    const x2 = 1.0 - x1;
    if (x1 <= 0.0) {
        return [Math.exp(A12), 1.0];
    }
    if (x1 >= 1.0) {
        return [1.0, Math.exp(A21)];
    }
    
    // Modelo de Margules de dos parámetros
    const lnGamma1 = x2 * x2 * (A12 + 2.0 * (A21 - A12) * x1);
    const lnGamma2 = x1 * x1 * (A21 + 2.0 * (A12 - A21) * x2);
    
    return [Math.exp(lnGamma1), Math.exp(lnGamma2)];
}

// Algoritmo Bubble Point Temperature (BUBL T)
// Encuentra T tal que x1*gamma1*Psat1(T) + x2*gamma2*Psat2(T) - P = 0
function solveBubbleT(x1, A12, A21, P_kpa) {
    const [gamma1, gamma2] = getGamma(x1, A12, A21);
    const x2 = 1.0 - x1;
    
    // Obtener temperaturas límites de componentes puros para acotar la búsqueda
    const Tsat1 = getTsat(P_kpa, state.A1, state.B1, state.C1);
    const Tsat2 = getTsat(P_kpa, state.A2, state.B2, state.C2);
    
    // Ampliar límites para contemplar azeótropos de mínima/máxima
    let T_min = Math.min(Tsat1, Tsat2) - 25.0;
    let T_max = Math.max(Tsat1, Tsat2) + 25.0;
    
    // Método de Bisección
    for (let iter = 0; iter < 100; iter++) {
        const T_mid = (T_min + T_max) / 2.0;
        const Ps1 = getPsat(T_mid, state.A1, state.B1, state.C1);
        const Ps2 = getPsat(T_mid, state.A2, state.B2, state.C2);
        
        const f_mid = x1 * gamma1 * Ps1 + x2 * gamma2 * Ps2 - P_kpa;
        
        if (Math.abs(f_mid) < 1e-7) {
            return T_mid;
        }
        
        const Ps1_min = getPsat(T_min, state.A1, state.B1, state.C1);
        const Ps2_min = getPsat(T_min, state.A2, state.B2, state.C2);
        const f_min = x1 * gamma1 * Ps1_min + x2 * gamma2 * Ps2_min - P_kpa;
        
        if (f_min * f_mid < 0) {
            T_max = T_mid;
        } else {
            T_min = T_mid;
        }
    }
    
    return (T_min + T_max) / 2.0;
}

// Resolver VLE para un punto dado x1
function calculateVLEPoint(x1) {
    const x2 = 1.0 - x1;
    const [gamma1, gamma2] = getGamma(x1, state.A12, state.A21);
    const T = solveBubbleT(x1, state.A12, state.A21, state.P);
    const Psat1 = getPsat(T, state.A1, state.B1, state.C1);
    const Psat2 = getPsat(T, state.A2, state.B2, state.C2);
    
    // Ley de Raoult Modificada: y1 * P = x1 * gamma1 * Psat1
    const y1 = (x1 * gamma1 * Psat1) / state.P;
    const y2 = 1.0 - y1;
    
    return {
        x1, x2,
        gamma1, gamma2,
        T,
        Psat1, Psat2,
        y1, y2
    };
}

// Calcular toda la curva ELV (0 a 1)
function generateVLEData() {
    const points = [];
    const steps = 50; // Para obtener una curva suave
    for (let i = 0; i <= steps; i++) {
        const x1 = i / steps;
        points.push(calculateVLEPoint(x1));
    }
    state.vleData = points;
}

// Búsqueda del Azeótropo
// Un azeótropo ocurre donde y1 - x1 = 0 en el intervalo abierto (0, 1)
function findAzeotrope() {
    let az_x = null;
    let az_T = null;
    
    // Buscamos un cambio de signo en (y1 - x1) a lo largo de la curva generada
    const len = state.vleData.length;
    for (let i = 0; i < len - 1; i++) {
        const pt1 = state.vleData[i];
        const pt2 = state.vleData[i+1];
        
        // Evitamos los extremos puros x1 = 0 y x1 = 1
        if (pt1.x1 === 0 || pt2.x1 === 1) continue;
        
        const diff1 = pt1.y1 - pt1.x1;
        const diff2 = pt2.y1 - pt2.x1;
        
        if (diff1 * diff2 < 0) {
            // Existe un azeótropo entre pt1.x1 y pt2.x1. Hacemos bisección sobre x1.
            let x_min = pt1.x1;
            let x_max = pt2.x1;
            
            for (let iter = 0; iter < 50; iter++) {
                const x_mid = (x_min + x_max) / 2.0;
                const vle = calculateVLEPoint(x_mid);
                const diff_mid = vle.y1 - vle.x1;
                
                if (Math.abs(diff_mid) < 1e-6) {
                    az_x = x_mid;
                    az_T = vle.T;
                    break;
                }
                
                const vle_min = calculateVLEPoint(x_min);
                const diff_min = vle_min.y1 - vle_min.x1;
                
                if (diff_min * diff_mid < 0) {
                    x_max = x_mid;
                } else {
                    x_min = x_mid;
                }
            }
            if (az_x === null) {
                az_x = (x_min + x_max) / 2.0;
                az_T = calculateVLEPoint(az_x).T;
            }
            break;
        }
    }
    
    return az_x !== null ? { x1: az_x, T: az_T } : null;
}

// Inicialización de Gráficos con Chart.js
function initCharts() {
    const fontColor = '#9ca3af';
    const gridColor = 'rgba(255, 255, 255, 0.06)';
    const fontConfig = {
        family: "'Inter', sans-serif",
        size: 11
    };

    // 1. Diagrama T-x-y
    const ctxTxy = document.getElementById('txyChartCanvas').getContext('2d');
    txyChart = new Chart(ctxTxy, {
        type: 'line',
        data: {
            datasets: [
                {
                    label: 'Líquido Saturado (x₁)',
                    borderColor: '#10b981', // Emerald
                    backgroundColor: 'rgba(16, 185, 129, 0.05)',
                    borderWidth: 2.5,
                    pointRadius: 0,
                    data: [],
                    fill: false
                },
                {
                    label: 'Vapor Saturado (y₁)',
                    borderColor: '#f59e0b', // Amber
                    backgroundColor: 'rgba(245, 158, 11, 0.05)',
                    borderWidth: 2.5,
                    pointRadius: 0,
                    data: [],
                    fill: false
                },
                {
                    label: 'Estado Actual',
                    borderColor: '#ef4444', // Rose
                    backgroundColor: '#ef4444',
                    borderWidth: 1.5,
                    pointRadius: 5,
                    pointHoverRadius: 7,
                    showLine: true,
                    fill: false,
                    data: [] // 2 puntos: [x1, T] y [y1, T]
                }
            ]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            plugins: {
                legend: {
                    labels: { color: fontColor, font: fontConfig }
                },
                tooltip: {
                    callbacks: {
                        label: function(context) {
                            return `${context.dataset.label}: (${context.parsed.x.toFixed(3)}, ${context.parsed.y.toFixed(2)} °C)`;
                        }
                    }
                }
            },
            scales: {
                x: {
                    type: 'linear',
                    position: 'bottom',
                    min: 0,
                    max: 1,
                    title: { display: true, text: 'Fracción molar x₁, y₁ (Acetona)', color: fontColor, font: fontConfig },
                    grid: { color: gridColor },
                    ticks: { color: fontColor, font: fontConfig }
                },
                y: {
                    title: { display: true, text: 'Temperatura (°C)', color: fontColor, font: fontConfig },
                    grid: { color: gridColor },
                    ticks: { color: fontColor, font: fontConfig }
                }
            }
        }
    });

    // 2. Diagrama x-y
    const ctxXy = document.getElementById('xyChartCanvas').getContext('2d');
    xyChart = new Chart(ctxXy, {
        type: 'line',
        data: {
            datasets: [
                {
                    label: 'Curva de Equilibrio',
                    borderColor: '#8b5cf6', // Purple
                    borderWidth: 2.5,
                    pointRadius: 0,
                    data: [],
                    fill: false
                },
                {
                    label: 'Diagonal x=y',
                    borderColor: 'rgba(255, 255, 255, 0.25)',
                    borderWidth: 1.5,
                    borderDash: [5, 5],
                    pointRadius: 0,
                    data: [{x:0, y:0}, {x:1, y:1}],
                    fill: false
                },
                {
                    label: 'Punto de Operación',
                    borderColor: '#ef4444',
                    backgroundColor: '#ef4444',
                    pointRadius: 6,
                    showLine: false,
                    data: []
                },
                {
                    label: 'Azeótropo',
                    borderColor: '#ef4444',
                    backgroundColor: 'transparent',
                    pointBorderColor: '#ddd6fe',
                    pointBackgroundColor: '#8b5cf6',
                    pointRadius: 7,
                    pointBorderWidth: 2,
                    showLine: false,
                    data: []
                }
            ]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            plugins: {
                legend: {
                    labels: { color: fontColor, font: fontConfig }
                }
            },
            scales: {
                x: {
                    type: 'linear',
                    position: 'bottom',
                    min: 0,
                    max: 1,
                    title: { display: true, text: 'Fracción molar en líquido x₁', color: fontColor, font: fontConfig },
                    grid: { color: gridColor },
                    ticks: { color: fontColor, font: fontConfig }
                },
                y: {
                    min: 0,
                    max: 1,
                    title: { display: true, text: 'Fracción molar en vapor y₁', color: fontColor, font: fontConfig },
                    grid: { color: gridColor },
                    ticks: { color: fontColor, font: fontConfig }
                }
            }
        }
    });

    // 3. Diagrama Coeficientes de Actividad (Gamma)
    const ctxGamma = document.getElementById('gammaChartCanvas').getContext('2d');
    gammaChart = new Chart(ctxGamma, {
        type: 'line',
        data: {
            datasets: [
                {
                    label: 'γ₁ (Acetona)',
                    borderColor: '#10b981',
                    borderWidth: 2,
                    pointRadius: 0,
                    data: [],
                    fill: false
                },
                {
                    label: 'γ₂ (Metanol)',
                    borderColor: '#f59e0b',
                    borderWidth: 2,
                    pointRadius: 0,
                    data: [],
                    fill: false
                },
                {
                    label: 'Estado Actual',
                    borderColor: '#ef4444',
                    backgroundColor: '#ef4444',
                    borderWidth: 1.5,
                    pointRadius: 5,
                    showLine: true,
                    fill: false,
                    data: [] // 2 puntos correspondientes a gamma1 y gamma2 actuales
                }
            ]
        },
        options: {
            responsive: true,
            maintainAspectRatio: false,
            plugins: {
                legend: {
                    labels: { color: fontColor, font: fontConfig }
                }
            },
            scales: {
                x: {
                    type: 'linear',
                    position: 'bottom',
                    min: 0,
                    max: 1,
                    title: { display: true, text: 'Fracción molar en líquido x₁', color: fontColor, font: fontConfig },
                    grid: { color: gridColor },
                    ticks: { color: fontColor, font: fontConfig }
                },
                y: {
                    title: { display: true, text: 'Coeficiente de actividad γ', color: fontColor, font: fontConfig },
                    grid: { color: gridColor },
                    ticks: { color: fontColor, font: fontConfig }
                }
            }
        }
    });
}

// Actualizar los Datos de las Gráficas
function updateCharts() {
    if (!txyChart || !xyChart || !gammaChart) return;

    // 1. Datos para T-x-y
    const txyDataX = state.vleData.map(pt => ({ x: pt.x1, y: pt.T }));
    const txyDataY = state.vleData.map(pt => ({ x: pt.y1, y: pt.T }));
    
    txyChart.data.datasets[0].data = txyDataX;
    txyChart.data.datasets[1].data = txyDataY;
    
    // Punto de operación actual en T-x-y (línea horizontal que une líquido y vapor saturados)
    const currentPoint = calculateVLEPoint(state.x1);
    txyChart.data.datasets[2].data = [
        { x: currentPoint.x1, y: currentPoint.T },
        { x: currentPoint.y1, y: currentPoint.T }
    ];
    
    txyChart.update('none'); // Update smoothly without full animation

    // 2. Datos para x-y
    const xyCurveData = state.vleData.map(pt => ({ x: pt.x1, y: pt.y1 }));
    xyChart.data.datasets[0].data = xyCurveData;
    
    // Punto de operación actual en x-y
    xyChart.data.datasets[2].data = [{ x: currentPoint.x1, y: currentPoint.y1 }];
    
    // Si hay un azeótropo, mostrarlo en la curva
    const az = findAzeotrope();
    if (az) {
        xyChart.data.datasets[3].data = [{ x: az.x1, y: az.x1 }];
        xyChart.data.datasets[3].label = `Azeótropo (x₁ = ${az.x1.toFixed(3)})`;
    } else {
        xyChart.data.datasets[3].data = [];
        xyChart.data.datasets[3].label = 'Azeótropo (No detectado)';
    }
    
    xyChart.update('none');

    // 3. Datos para Gamma
    const gammaData1 = state.vleData.map(pt => ({ x: pt.x1, y: pt.gamma1 }));
    const gammaData2 = state.vleData.map(pt => ({ x: pt.x1, y: pt.gamma2 }));
    
    gammaChart.data.datasets[0].data = gammaData1;
    gammaChart.data.datasets[1].data = gammaData2;
    
    // Estado actual en Gamma (línea vertical que une gamma1 y gamma2)
    gammaChart.data.datasets[2].data = [
        { x: currentPoint.x1, y: currentPoint.gamma1 },
        { x: currentPoint.x1, y: currentPoint.gamma2 }
    ];
    
    gammaChart.update('none');
}

// Renderizar la sección interactiva "Paso a Paso"
function updateStepByStep() {
    const pt = calculateVLEPoint(state.x1);
    
    // Tarjetas informativas
    document.getElementById('current-x1-display').innerText = pt.x1.toFixed(3);
    document.getElementById('current-y1-display').innerText = pt.y1.toFixed(3);
    document.getElementById('current-T-display').innerText = pt.T.toFixed(2);
    
    // Verificar azeótropo general
    const az = findAzeotrope();
    const azCard = document.getElementById('az-card-val');
    if (az) {
        azCard.innerHTML = `Sí (x₁ = ${az.x1.toFixed(3)}) <span class="azeotrope-badge yes">Azeótropo</span>`;
    } else {
        azCard.innerHTML = `No detectado <span class="azeotrope-badge no">Ideal/Casi ideal</span>`;
    }

    // Paso 1: Inicialización
    const step1El = document.getElementById('step-1-code');
    step1El.innerHTML = `// Datos actuales del sistema
x₁ = ${pt.x1.toFixed(4)} (Fracción Acetona en líquido)
x₂ = 1 - x₁ = ${pt.x2.toFixed(4)} (Fracción Metanol en líquido)
P = ${state.P.toFixed(3)} kPa (Presión total del sistema)

Constantes de Margules:
A₁₂ = ${state.A12.toFixed(4)}
A₂₁ = ${state.A21.toFixed(4)}

Ecuación de Antoine (Acetona): A=${state.A1}, B=${state.B1}, C=${state.C1}
Ecuación de Antoine (Metanol): A=${state.A2}, B=${state.B2}, C=${state.C2}`;

    // Paso 2: Coeficientes de Actividad (Margules)
    const step2El = document.getElementById('step-2-code');
    const lnG1 = (pt.x2**2) * (state.A12 + 2.0 * (state.A21 - state.A12) * pt.x1);
    const lnG2 = (pt.x1**2) * (state.A21 + 2.0 * (state.A12 - state.A21) * pt.x2);
    
    step2El.innerHTML = `<div class="math-eq">ln(γ₁) = x₂² * [ A₁₂ + 2 * (A₂₁ - A₁₂) * x₁ ]</div>` +
        `ln(γ₁) = (${pt.x2.toFixed(4)})² * [ ${state.A12.toFixed(4)} + 2 * (${state.A21.toFixed(4)} - ${state.A12.toFixed(4)}) * ${pt.x1.toFixed(4)} ]\n` +
        `ln(γ₁) = ${(pt.x2**2).toFixed(4)} * [ ${state.A12.toFixed(4)} + 2 * (${(state.A21 - state.A12).toFixed(4)}) * ${pt.x1.toFixed(4)} ]\n` +
        `ln(γ₁) = ${lnG1.toFixed(5)} => <b>γ₁ = ${pt.gamma1.toFixed(5)}</b>\n\n` +
        `<div class="math-eq">ln(γ₂) = x₁² * [ A₂₁ + 2 * (A₁₂ - A₂₁) * x₂ ]</div>` +
        `ln(γ₂) = (${pt.x1.toFixed(4)})² * [ ${state.A21.toFixed(4)} + 2 * (${state.A12.toFixed(4)} - ${state.A21.toFixed(4)}) * ${pt.x2.toFixed(4)} ]\n` +
        `ln(γ₂) = ${(pt.x1**2).toFixed(4)} * [ ${state.A21.toFixed(4)} + 2 * (${(state.A12 - state.A21).toFixed(4)}) * ${pt.x2.toFixed(4)} ]\n` +
        `ln(γ₂) = ${lnG2.toFixed(5)} => <b>γ₂ = ${pt.gamma2.toFixed(5)}</b>`;

    // Paso 3: Temperatura de Burbuja
    const step3El = document.getElementById('step-3-code');
    const Ps1 = getPsat(pt.T, state.A1, state.B1, state.C1);
    const Ps2 = getPsat(pt.T, state.A2, state.B2, state.C2);
    const bubbleSum = pt.x1 * pt.gamma1 * Ps1 + pt.x2 * pt.gamma2 * Ps2;
    
    step3El.innerHTML = `<div class="math-eq">Ecuación de burbuja: x₁ * γ₁ * P₁ˢᵃᵗ(T) + x₂ * γ₂ * P₂ˢᵃᵗ(T) = P</div>` +
        `Sustituyendo constantes y resolviendo numéricamente mediante el método de bisección:\n` +
        `Buscando temperatura T para que la suma sea = ${state.P.toFixed(3)} kPa...\n\n` +
        `<b>Temperatura convergida: T = ${pt.T.toFixed(4)} °C</b>\n\n` +
        `A esta temperatura:\n` +
        `P₁ˢᵃᵗ(${pt.T.toFixed(2)} °C) = exp(${state.A1} - ${state.B1} / (${pt.T.toFixed(2)} + ${state.C1})) = <b>${Ps1.toFixed(3)} kPa</b>\n` +
        `P₂ˢᵃᵗ(${pt.T.toFixed(2)} °C) = exp(${state.A2} - ${state.B2} / (${pt.T.toFixed(2)} + ${state.C2})) = <b>${Ps2.toFixed(3)} kPa</b>\n\n` +
        `Comprobación:\n` +
        `(${pt.x1.toFixed(3)} * ${pt.gamma1.toFixed(4)} * ${Ps1.toFixed(2)}) + (${pt.x2.toFixed(3)} * ${pt.gamma2.toFixed(4)} * ${Ps2.toFixed(2)})\n` +
        `= ${ (pt.x1 * pt.gamma1 * Ps1).toFixed(2) } + ${ (pt.x2 * pt.gamma2 * Ps2).toFixed(2) }\n` +
        `= ${bubbleSum.toFixed(3)} kPa ≈ ${state.P.toFixed(3)} kPa (¡Error < 10⁻⁷ kPa!)`;

    // Paso 4: Fracción de Vapor y_i
    const step4El = document.getElementById('step-4-code');
    step4El.innerHTML = `<div class="math-eq">y₁ = (x₁ * γ₁ * P₁ˢᵃᵗ) / P</div>` +
        `y₁ = (${pt.x1.toFixed(4)} * ${pt.gamma1.toFixed(4)} * ${Ps1.toFixed(3)}) / ${state.P.toFixed(3)}\n` +
        `y₁ = ${ (pt.x1 * pt.gamma1 * Ps1).toFixed(3) } / ${state.P.toFixed(3)}\n` +
        `<b>y₁ = ${pt.y1.toFixed(5)}</b> (Fracción Acetona en vapor)\n\n` +
        `<div class="math-eq">y₂ = 1 - y₁</div>` +
        `y₂ = 1 - ${pt.y1.toFixed(5)}\n` +
        `<b>y₂ = ${pt.y2.toFixed(5)}</b> (Fracción Metanol en vapor)`;

    // Resaltar fila en la tabla de datos
    highlightTableRow(pt.x1);
}

// Renderizar y actualizar la tabla completa de datos
function updateDataTable() {
    const tableBody = document.querySelector('#vle-table tbody');
    tableBody.innerHTML = '';
    
    state.vleData.forEach(pt => {
        const row = document.createElement('tr');
        row.id = `vle-row-${Math.round(pt.x1 * 100)}`;
        row.innerHTML = `
            <td>${pt.x1.toFixed(2)}</td>
            <td>${pt.x2.toFixed(2)}</td>
            <td>${pt.gamma1.toFixed(4)}</td>
            <td>${pt.gamma2.toFixed(4)}</td>
            <td>${pt.T.toFixed(2)}</td>
            <td>${pt.y1.toFixed(4)}</td>
            <td>${pt.y2.toFixed(4)}</td>
        `;
        tableBody.appendChild(row);
    });
}

// Resaltar la fila más cercana al x1 interactivo
function highlightTableRow(x1) {
    const targetIdx = Math.round(x1 * 50) * (2); // Convert to scale of 100
    // Buscar la fila con el ID más cercano
    const rows = document.querySelectorAll('#vle-table tbody tr');
    rows.forEach(r => r.classList.remove('highlight-row'));
    
    let closestRow = null;
    let minDiff = Infinity;
    rows.forEach(row => {
        const rowX1 = parseFloat(row.cells[0].innerText);
        const diff = Math.abs(rowX1 - x1);
        if (diff < minDiff) {
            minDiff = diff;
            closestRow = row;
        }
    });
    
    if (closestRow) {
        closestRow.classList.add('highlight-row');
    }
}

// Sincronizar todos los inputs numéricos con el estado
function syncInputsToState() {
    document.getElementById('comp1-name').value = state.comp1;
    document.getElementById('comp2-name').value = state.comp2;
    document.getElementById('antoine-a1').value = state.A1;
    document.getElementById('antoine-b1').value = state.B1;
    document.getElementById('antoine-c1').value = state.C1;
    document.getElementById('antoine-a2').value = state.A2;
    document.getElementById('antoine-b2').value = state.B2;
    document.getElementById('antoine-c2').value = state.C2;
    document.getElementById('margules-a12').value = state.A12;
    document.getElementById('margules-a21').value = state.A21;
    
    // Sincronizar presión según unidad seleccionada
    const rawP = P_CONVERSIONS[state.pressureUnit].fromKpa(state.P);
    document.getElementById('sys-pressure').value = parseFloat(rawP.toFixed(4));
    document.getElementById('pressure-unit').value = state.pressureUnit;
    
    // Slider
    document.getElementById('x1-slider').value = state.x1;
    document.getElementById('x1-val').innerText = state.x1.toFixed(3);
}

// Cargar un sistema preconfigurado
function loadSystem(sysKey) {
    state.selectedSystem = sysKey;
    const sys = preconfiguredSystems[sysKey];
    
    state.comp1 = sys.comp1;
    state.comp2 = sys.comp2;
    state.A1 = sys.A1;
    state.B1 = sys.B1;
    state.C1 = sys.C1;
    state.A2 = sys.A2;
    state.B2 = sys.B2;
    state.C2 = sys.C2;
    state.A12 = sys.A12;
    state.A21 = sys.A21;
    
    // Deshabilitar o habilitar inputs según sea personalizado
    const isCustom = sysKey === 'custom';
    const inputs = [
        'comp1-name', 'comp2-name',
        'antoine-a1', 'antoine-b1', 'antoine-c1',
        'antoine-a2', 'antoine-b2', 'antoine-c2',
        'margules-a12', 'margules-a21'
    ];
    inputs.forEach(id => {
        document.getElementById(id).disabled = !isCustom;
    });
    
    recalculateAll();
}

// Recalcular todo
function recalculateAll() {
    generateVLEData();
    updateCharts();
    updateStepByStep();
    updateDataTable();
    syncInputsToState();
}

// Exportar datos a CSV
function exportCSV() {
    let csvContent = `data:text/csv;charset=utf-8,`;
    csvContent += `Sistema: ${state.comp1} / ${state.comp2}\n`;
    csvContent += `Presión: ${state.P.toFixed(3)} kPa\n`;
    csvContent += `Constantes Margules: A12=${state.A12}, A21=${state.A21}\n\n`;
    csvContent += `x1,x2,gamma1,gamma2,T(C),y1,y2\n`;
    
    state.vleData.forEach(pt => {
        csvContent += `${pt.x1.toFixed(4)},${pt.x2.toFixed(4)},${pt.gamma1.toFixed(6)},${pt.gamma2.toFixed(6)},${pt.T.toFixed(4)},${pt.y1.toFixed(6)},${pt.y2.toFixed(6)}\n`;
    });
    
    const encodedUri = encodeURI(csvContent);
    const link = document.createElement("a");
    link.setAttribute("href", encodedUri);
    link.setAttribute("download", `ELV_${state.comp1.replace(/\s+/g, '')}_${state.comp2.replace(/\s+/g, '')}.csv`);
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
}

// Event Listeners y Configuración Inicial
document.addEventListener('DOMContentLoaded', () => {
    // Inicializar gráficos
    initCharts();
    
    // Cargar sistema predeterminado (Acetona/Metanol)
    loadSystem('acetone-methanol');
    
    // Selector de sistema
    document.getElementById('system-select').addEventListener('change', (e) => {
        loadSystem(e.target.value);
    });
    
    // Sliders e inputs de análisis
    const slider = document.getElementById('x1-slider');
    slider.addEventListener('input', (e) => {
        state.x1 = parseFloat(e.target.value);
        document.getElementById('x1-val').innerText = state.x1.toFixed(3);
        
        // Actualizar solo los puntos móviles de los gráficos y la sección paso a paso
        updateStepByStep();
        
        const currentPoint = calculateVLEPoint(state.x1);
        txyChart.data.datasets[2].data = [
            { x: currentPoint.x1, y: currentPoint.T },
            { x: currentPoint.y1, y: currentPoint.T }
        ];
        txyChart.update('none');
        
        xyChart.data.datasets[2].data = [{ x: currentPoint.x1, y: currentPoint.y1 }];
        xyChart.update('none');
        
        gammaChart.data.datasets[2].data = [
            { x: currentPoint.x1, y: currentPoint.gamma1 },
            { x: currentPoint.x1, y: currentPoint.gamma2 }
        ];
        gammaChart.update('none');
    });

    // Inputs numéricos del sistema (solo activos si es Personalizado)
    const numericInputs = [
        { id: 'antoine-a1', stateKey: 'A1' },
        { id: 'antoine-b1', stateKey: 'B1' },
        { id: 'antoine-c1', stateKey: 'C1' },
        { id: 'antoine-a2', stateKey: 'A2' },
        { id: 'antoine-b2', stateKey: 'B2' },
        { id: 'antoine-c2', stateKey: 'C2' },
        { id: 'margules-a12', stateKey: 'A12' },
        { id: 'margules-a21', stateKey: 'A21' }
    ];
    
    numericInputs.forEach(item => {
        document.getElementById(item.id).addEventListener('change', (e) => {
            if (state.selectedSystem === 'custom') {
                state[item.stateKey] = parseFloat(e.target.value);
                recalculateAll();
            }
        });
    });
    
    document.getElementById('comp1-name').addEventListener('change', (e) => {
        if (state.selectedSystem === 'custom') {
            state.comp1 = e.target.value;
            recalculateAll();
        }
    });
    
    document.getElementById('comp2-name').addEventListener('change', (e) => {
        if (state.selectedSystem === 'custom') {
            state.comp2 = e.target.value;
            recalculateAll();
        }
    });
    
    // Input de presión y cambio de unidad
    document.getElementById('sys-pressure').addEventListener('change', (e) => {
        const val = parseFloat(e.target.value);
        state.P = P_CONVERSIONS[state.pressureUnit].toKpa(val);
        recalculateAll();
    });
    
    document.getElementById('pressure-unit').addEventListener('change', (e) => {
        const oldUnit = state.pressureUnit;
        const newUnit = e.target.value;
        state.pressureUnit = newUnit;
        
        // Convertir la lectura mostrada en pantalla
        const rawP = P_CONVERSIONS[oldUnit].toKpa(parseFloat(document.getElementById('sys-pressure').value));
        const newPVal = P_CONVERSIONS[newUnit].fromKpa(rawP);
        document.getElementById('sys-pressure').value = parseFloat(newPVal.toFixed(4));
    });
    
    // Control de pestañas (Tabs)
    const tabBtns = document.querySelectorAll('.tab-btn');
    tabBtns.forEach(btn => {
        btn.addEventListener('click', (e) => {
            tabBtns.forEach(b => b.classList.remove('active'));
            document.querySelectorAll('.tab-content').forEach(c => c.classList.remove('active'));
            
            btn.classList.add('active');
            const targetId = btn.getAttribute('data-target');
            document.getElementById(targetId).classList.add('active');
        });
    });
    
    // Botón exportar CSV
    document.getElementById('btn-export').addEventListener('click', () => {
        exportCSV();
    });
    
    // Botón restaurar ejercicio (Acetona/Metanol)
    document.getElementById('btn-reset-exercise').addEventListener('click', () => {
        document.getElementById('system-select').value = 'acetone-methanol';
        state.pressureUnit = 'kPa';
        state.P = 101.325; // 1 atm en kPa
        state.x1 = 0.40;
        loadSystem('acetone-methanol');
    });
});
