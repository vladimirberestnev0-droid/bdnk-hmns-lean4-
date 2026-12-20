# RelativisticVortexGW

[![RelativisticVortexGW CI](https://github.com/vladimirberestnev0-droid/bdnk-hmns-lean4-/actions/workflows/ci.yml/badge.svg)](https://github.com/vladimirberestnev0-droid/bdnk-hmns-lean4-/actions) ![Lean 4](https://img.shields.io/badge/Lean_4-v4.32.0--rc1-blue) ![Custom Axioms](https://img.shields.io/badge/Custom_Axioms-0-brightgreen) ![Sorry](https://img.shields.io/badge/sorry-0-brightgreen)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25457477.svg)](https://doi.org/10.5281/zenodo.25457477)

Формальная верификация в **Lean 4** и численное моделирование **причинной релятивистской гидродинамики с памятью (BDNK / формула Кубо)** в применении к пост-мерджерным гравитационно-волновым сигналам от слияния нейтронных звёзд (**HMNS**) и когерентному байесовскому стекингу в детекторах третьего поколения (**Einstein Telescope**).

---

## Методологическая прозрачность

В проекте строго разделены **утверждения, доказанные из первых принципов**, и **феноменологические параметризации**:

1. **Доказано конструктивно из первых принципов (Lean 4 / Mathlib):**
   * Вывод характеристических полиномов `3×3` и `4×4` через `Matrix.det` и блочные определители (`Matrix.det_fromBlocks_zero₂₁`).
   * Подсветовая причинность `(ω/k)² ≤ c²` всех сдвиговых и релаксационных мод, включая системы в лоренцевском бусте (`v ≠ 0`) и недиагональные `4×4` системы с перекрёстной связью.
   * Монотонное затухание энергии возмущений `E'(t) = -π(t)² / η_eff ≤ 0` из системы ОДУ Израэля — Стюарта / BDNK (`HasDerivAt` + формула Ньютона — Лейбница).
   * Микроскопический вывод квадратичной поправки `κ_eff = τ₁(τ₂ - τ₁)` из двухмасштабного ядра памяти Кубо и зануление линейного члена `O(ω)` из симметрии Онзагера.
   * Вывод сдвига пиковой частоты HMNS `ω_HMNS = √(ω₀² - γ_eff²) < ω_std` из ОДУ 2-го порядка, лоренцевского спектра из несобственного интеграла Фурье — Лапласа и наблюдаемого инварианта `ω_HMNS² + (Δω_FWHM/2)² = ω₀²`.
   * Выигрыш когерентного стекинга `SNR_coh = √N · ρ₀` через неравенство Коши — Буняковского в `EuclideanSpace ℝ (Fin N)`, гильбертова фазовая инвариантность и сквозной порог восстановления `φ⁴ < N(1 - σ_φ²/2)²`.

2. **Феноменологические параметризации (явно изолированы как входные профили):**
   * Квадратичный и логарифмический профили перенормировки `φ²(ω) = 1 + κ ω²` и `φ_log²(ω) = 1 + κ ω² ln(1 + (ω/ω₀)²)` заданы в `Common/Base.lean` как эффективные макроскопические параметризации частотной дисперсии транспортных коэффициентов.

---

## Структура репозитория

```text
RelativisticVortexGW/
├── RelativisticVortexGW/
│   ├── Common/
│   │   └── Base.lean                       # Конформные профили φ²(ω) и евклидовы пространства
│   ├── Layer1_CausalBDNK/
│   │   ├── ShearCausality.lean             # 3×3 матрица BDNK, det, причинность и инвариантность φ²
│   │   ├── VorticityRelaxation4x4.lean     # 4×4 редукция порядка (Fin 2 ⊕ Fin 2) без неустойчивостей
│   │   ├── Coupled4x4Hyperbolicity.lean    # Строгая гиперболичность недиагональной 4×4 системы
│   │   ├── BoostedCausality.lean           # Причинность и дискриминант Δ ≥ 0 при лоренц-бусте v ≠ 0
│   │   ├── EnergyDissipation.lean          # Затухание энергии E'(t) = -π²/η_eff через HasDerivAt
│   │   ├── TwoScaleKubo.lean               # Вывод κ_eff = τ₁(τ₂ - τ₁) из ядра памяти Кубо
│   │   └── VortexRenormalization.lean      # Усреднение cos²(ωt), симметрия Онзагера и O(ω²)
│   ├── Layer2_BNSPostMerger/
│   │   ├── HMNSFrequencyShift.lean         # Сдвиг частоты ω_HMNS из ОДУ 2-го порядка
│   │   ├── LorentzSpectrumFourier.lean     # Лоренцевский спектр из несобственного интеграла Фурье
│   │   └── EoSInvarianceObservables.lean   # Инвариант ω_HMNS² + (Δω_FWHM/2)² = ω₀² против смягчения УрС
│   ├── Layer3_CoherentGW/
│   │   ├── CoherentStackingBayes.lean      # Выигрыш √N по КБШ, аддитивность ln B и дефазировка
│   │   └── PhaseInvariantStacking.lean     # Гильбертова фазовая инвариантность и N_min = 72 для ET
│   ├── Bridge.lean                         # Сквозная связка Layer 1 → Layer 2 → Layer 3
│   └── Audit.lean                          # Единая проверка #print axioms для всех теорем
├── bns_postmerger_sim/
│   └── hmns_spectrum_sim.py                # Численная симуляция спектра HMNS и инварианта УрС
├── gw_coherent_pipeline/
│   └── coherent_stacking_et.py             # Моделирование когерентного стекинга и дефазировки для ET
├── ALL_THEOREMS.md                         # Полный каталог доказанных теорем и свидетелей
├── lakefile.toml                           # Конфигурация Lean 4 (v4.32.0-rc1) + Mathlib
└── requirements.txt                        # Зависимости Python
```

---

## Быстрый старт и верификация

### 1. Сборка и проверка доказательств в Lean 4
```powershell
lake build
lake env lean RelativisticVortexGW\Audit.lean
```
Все теоремы опираются исключительно на стандартные аксиомы Lean (`[propext, Classical.choice, Quot.sound]`), без `sorry` и пользовательских аксиом.

### 2. Запуск численных скриптов Python
```powershell
pip install -r requirements.txt
python bns_postmerger_sim\hmns_spectrum_sim.py
python gw_coherent_pipeline\coherent_stacking_et.py
```

---

## Соответствие математических формул (Lean 4 ↔ Python)

| Физическая величина / Теорема | Модуль в Lean 4 | Реализация в Python | Статус |
| :--- | :--- | :--- | :--- |
| **Конформный профиль** `φ²(ω) = 1 + κ ω²` | `Common/Base.lean` | `1.0 + kappa * omega0**2` | Точное совпадение |
| **Ядро памяти Кубо** `κ_eff = τ₁(τ₂ - τ₁)` | `Layer1_CausalBDNK/TwoScaleKubo.lean` | `tau1 * (tau2 - tau1)` | Точное совпадение |
| **Пиковая частота HMNS** `ω_HMNS = √(ω₀² - γ_eff²)` | `Layer2_BNSPostMerger/HMNSFrequencyShift.lean` | `np.sqrt(omega0**2 - gamma_eff**2)` | Точное совпадение |
| **Инвариант УрС** `ω_HMNS² + (Δω_FWHM/2)² = ω₀²` | `Layer2_BNSPostMerger/EoSInvarianceObservables.lean` | `omega_hmns**2 + (fwhm_hmns / 2)**2` | Точное совпадение (`rel_err = 0`) |
| **Лоренцевский спектр** `γ / (γ² + Δω²)` | `Layer2_BNSPostMerger/LorentzSpectrumFourier.lean` | `gamma_eff / (gamma_eff**2 + domega**2)` | Точное совпадение |
| **Гильбертова огибающая** `√(x² + y²)` | `Layer3_CoherentGW/PhaseInvariantStacking.lean` | `np.sqrt(x**2 + y**2) / np.sqrt(norm_sq)` | Точное совпадение |
| **Порог стекинга ET** `N_min = 72` (`Δ ln B₀ = 0.0695`) | `Layer3_CoherentGW/CoherentStackingBayes.lean` | `N_min = 72`, `lnB = 5.0040 > 5.0` | Точное совпадение |

### Инженерная калибровка на реальном шуме LIGO (`gwosc_bayesian_kappa.py`)
Для обработки реальных 4096-секундных файлов GWOSC (H1/L1) в пайплайн добавлены три стандартные процедуры:
1. **Частотное отбеливание и полосовой фильтр Баттерворта (`1000–1900 Гц`)** — переводят цветной сейсмический шум LIGO в единичный белый гауссовский шум.
2. **Плавный фронт нарастания импульса (`0.5 мс`)** — устраняет краевой артефакт БПФ и сохраняет равенство квадратурных норм `‖h₀‖ = ‖h₉₀‖`.
3. **Байесовский штраф Оккама (`-ln φ²`)** — учитывает расширение эффективной полосы частот `Δf ∝ φ²` при сравнении гипотез разной длительности.

## Генерация графиков (`figures/`)
```powershell
py -m pip install -r requirements.txt
py bns_postmerger_sim\hmns_spectrum_sim.py
py gw_coherent_pipeline\coherent_stacking_et.py
py gw_coherent_pipeline\gwosc_bayesian_kappa.py
```

---

## Основные результаты и графики

### 1. Ядро памяти Кубо и сдвиг спектра HMNS (Layer 1 → Layer 2)
![Two-Scale Kubo Memory Kernel and HMNS Spectrum](figures/fig1_hmns_spectrum_kubo.png)
* **(a)** Сравнение точного двухмасштабного ядра памяти Кубо $\mathrm{Re}\,G(\omega)/\eta_0$ с квадратичной верхней огибающей $1 + \kappa_{\mathrm{eff}}\omega^2$ ($\kappa_{\mathrm{eff}} = \tau_1(\tau_2 - \tau_1)$).
* **(b)** Сдвиг пиковой частоты квадрупольного излучения HMNS вниз ($2794\ \text{Гц} \to 2707\ \text{Гц}$) и уширение лоренцевского пика при сохранении наблюдаемого инварианта УрС $\omega_{\mathrm{HMNS}}^2 + (\Delta\omega_{\mathrm{FWHM}}/2)^2 = \omega_0^2$.

### 2. Когерентный стекинг и порог обнаружения для Einstein Telescope (Layer 3)
![Einstein Telescope Coherent Stacking](figures/fig2_et_coherent_stacking.png)
* Рост совместного логарифма фактора Байеса $\ln B_{\mathrm{joint}}(N)$ при гильбертовом выравнивании фаз ($N_{\min} = 72$ для порога $\ln B = 5.0$) и дефазировке при гауссовском джиттере $\sigma_\varphi = 0.3\ \text{рад}$ ($N_{\min} = 79$) и $\sigma_\varphi = 0.5\ \text{рад}$ ($N_{\min} = 93$).

### 3. Валидация на реальных данных LIGO O2 из каталога GWOSC
![Hilbert-Aligned Coherent Scan on LIGO O2 Data](figures/fig3_gwosc_o2_bayesian_scan.png)
* **(a)** Амплитудно-профилированное обнаружение по 18 независимым сегментам H1+L1: нулевой уровень ложных срабатываний на чистом шуме O2 ($\max \Delta\ln B = 0.000$) и уверенное обнаружение подпороговых инжекций со случайными фазами ($\Delta\ln B(\kappa_{\mathrm{true}}) = 4495.09 \gg 5.0$).
* **(b)** Оценка параметра $\kappa$ с помощью фазово-маргинализованного правдоподобия Бесселя при калиброванной амплитуде ($\kappa_{\mathrm{rec}} = 27.0 \times 10^{-3}\ \text{мс}^2$ при $\kappa_{\mathrm{true}} = 18.0 \times 10^{-3}\ \text{мс}^2$ в реальном нестационарном шуме O2).
