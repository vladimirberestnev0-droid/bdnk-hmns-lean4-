# Реестр формализованных теорем и свидетелей (`RelativisticVortexGW`)

Верификация: **Lean 4 (`v4.32.0-rc1`) + Mathlib** | Заглушек `sorry`: **0** | Пользовательских аксиом: **0** (`[propext, Classical.choice, Quot.sound]`).

---

## Common (`RelativisticVortexGW/Common/Base.lean`)
* `conformalFactorSqQuad_ge_one` / `conformalFactorSqQuad_pos` — доказательство `φ²(ω) = 1 + κ ω² ≥ 1 > 0` при `κ ≥ 0`.
* `conformalFactorSqLog_ge_one` / `conformalFactorSqLog_pos` — доказательство `φ_log²(ω) = 1 + κ ω² ln(1 + (ω/ω₀)²) ≥ 1 > 0`.
* `dotVec3_eq_inner_euc3` — изометрия координатного скалярного произведения и структуры `EuclideanSpace ℝ (Fin 3)`.
* `witness_conformal_profiles` / `witness_euc3_orthonormal` — нетривиальные свидетели строгой положительности и ортонормированности.

---

## Layer 1: Причинная релятивистская гидродинамика BDNK и ядро памяти Кубо

### `Layer1_CausalBDNK/ShearCausality.lean`
* `det_shearCharacteristicMatrix` — прямой вывод характеристического полинома `3×3` сдвигового сектора через `Matrix.det_fin_three`: `det(ω I - k A) = ω(ω² - (η_eff / ((ε + p) τ_eff)) k²)`.
* `conformal_shear_speed_sq_invariant` — точное сокращение конформного фактора `φ²(ω) > 0` в скорости распространения сдвига.
* `shear_causality_from_characteristic_roots` — подсветовая причинность `(ω/k)² ≤ c²` при `η ≤ (ε + p) τ_π c²`.
* `witness_bdnk_shear_mode` — свидетель при `φ²(1) = 5 > 1` и `(ω/k)² = 1/4 ≤ 1`.

### `Layer1_CausalBDNK/VorticityRelaxation4x4.lean`
* `det_charMatrix4x4` — блочная факторизация `4×4` детерминанта (`Fin 2 ⊕ Fin 2`) через `Matrix.det_fromBlocks_zero₂₁` для редуцированной гиперболической системы первого порядка с релаксационным полем `Ω`.
* `causality_all_four_modes` — отсутствие неустойчивостей Остроградского и причинность всех 4 характеристических мод.
* `witness_4x4_vortex_relaxation_causal` — свидетель `4×4` системы при `φ² = 5`, `v_Ω = 3/4 c`.

### `Layer1_CausalBDNK/Coupled4x4Hyperbolicity.lean`
* `coupled_4x4_three_subluminal_real_roots` — доказательство строгой гиперболичности недиагональной `4×4` системы с перекрёстной связью `γ_c > 0` через теорему о промежуточном значении (`intermediate_value_Icc`): существование трёх различных вещественных подсветовых корней `-c < w₁ < -v_s < w₂ < v_s < w₃ < c`.
* `witness_coupled_4x4_hyperbolic` — свидетель при `v_s = 1/2`, `v_Ω = 1/4`, `γ_c = 1/8`.

### `Layer1_CausalBDNK/BoostedCausality.lean`
* `boostedDispersionPoly_eq_quadratic` — разложение дисперсионного полинома после преобразования Лоренца (`v ≠ 0`) в квадратный трёхчлен `A ω² + B(k) ω + C(k)`.
* `boosted_discriminant_eq_and_nonneg` — тождество дискриминанта `Δ = 4 v_s² k² (1 - v²/c²)² ≥ 0` (отсутствие конвективных неустойчивостей при `|v| < c`).
* `boosted_characteristic_speeds_causal` — причинность релятивистского сложения скоростей `|w_±| = |(v ± v_s)/(1 ± v v_s/c²)| ≤ c`.
* `witness_boosted_bdnk_stability` — свидетель при `v = 0.6c`, `v_s = 0.5c` (`w_+ = 11/13 c`, `w_- = 1/7 c`).

### `Layer1_CausalBDNK/EnergyDissipation.lean`
* `energy_deriv_from_is_system` — вывод баланса энергии возмущений `E'(t) = -π(t)² / η_eff ≤ 0` напрямую из системы ОДУ Израэля — Стюарта / BDNK через `HasDerivAt`.
* `energy_dissipation_newton_leibniz` / `energy_monotone_decay` — монотонное затухание энергии `E(t₁) ≤ E(t₀)` по формуле Ньютона — Лейбница.
* `witness_damped_is_energy_decay` — точный аналитический свидетель на затухающей осциллирующей моде `v(t) = e^{-t}(cos t + sin t)`.

### `Layer1_CausalBDNK/TwoScaleKubo.lean`
* `twoScaleDynamicViscosity_exact_expansion` — вывод действительной части динамической вязкости `Re G(ω) = η₀(1 + ω² τ₁ τ₂)/(1 + ω² τ₁²)` для двухмасштабного ядра памяти Кубо (`0 < τ₁ < τ₂`).
* `twoScaleDynamicViscosity_quadratic_bounds` — двусторонняя квадратичная огибающая `η₀(1 + κ_eff ω² - τ₁² κ_eff ω⁴) ≤ η_eff(ω) ≤ η₀(1 + κ_eff ω²)` с выведенным коэффициентом `κ_eff = τ₁(τ₂ - τ₁) > 0`.
* `witness_two_scale_kubo_kappa` — свидетель для `τ₁ = 0.1 мс`, `τ₂ = 3.5 мс` (`κ_eff = 0.34 мс²`).

### `Layer1_CausalBDNK/VortexRenormalization.lean`
* `period_average_cos_sq` — точное вычисление среднего за период `(1/T) ∫₀ᵀ cos²(ω t) dt = 1/2` через `HasDerivAt` и формулу Ньютона — Лейбница.
* `vorticity_renormalization_factor_derived` — микроскопический вывод множителя `1 + α_Ω ⟨Ω²⟩ = 1 + κ ω²` при `κ = α_Ω A² / (2 v_s²)`.
* `kubo_viscosity_even` / `kubo_linear_term_vanishes` — чётность вязкости Кубо из нечётности спектральной плотности Онзагера `ρ(-ω) = -ρ(ω)` и строгое зануление линейного члена `η_eff'(0) = 0`.
* `kubo_second_order_quadratic_bound` — оценка остатка второго порядка `|η_eff(ω) - η_eff(0)| ≤ (M/2) ω²`.

---

## Layer 2: Пост-мерджер слияния нейтронных звёзд (HMNS)

### `Layer2_BNSPostMerger/HMNSFrequencyShift.lean`
* `hasDerivAt_hmnsWaveform` / `damped_harmonic_ode_satisfied` — прямая проверка через `HasDerivAt`, что затухающий квадрупольный сигнал `h(t) = A e^{-γ_eff t} cos(ω_HMNS t)` решает ОДУ `h'' + 2γ_eff h' + ω₀² h = 0` при `ω_HMNS = √(ω₀² - γ_eff²)`.
* `conformal_hmns_frequency_shift_down` — строгий сдвиг пиковой частоты вниз `ω_HMNS < ω_std` при `φ² > 1`.
* `witness_hmns_quadrupole_shift` — свидетель сдвига с `ω_std = 4` до `ω_HMNS = 3` при `φ² = 4/3`.

### `Layer2_BNSPostMerger/LorentzSpectrumFourier.lean`
* `hasDerivAt_dampedCosPrimitive` / `intervalIntegral_dampedCos` — точное интегрирование `∫₀ᵀ e^{-γ t} cos(Δω t) dt` через первообразную.
* `improper_fourier_dampedCos_tendsto` — сходимость несобственного интеграла Фурье — Лапласа при `T → +∞` к лоренцевскому профилю `L(γ, Δω) = γ / (γ² + Δω²)`.
* `lorentzian_peak_suppression_of_phiSq_gt_one` — подавление резонансного пика `L(γ_eff, 0) < L(γ₀, 0)`.

### `Layer2_BNSPostMerger/EoSInvarianceObservables.lean`
* `observable_frequency_width_invariant` — наблюдаемый инвариант `ω_HMNS² + (Δω_FWHM/2)² = ω₀²`, восстанавливающий невязкую частоту УрС `ω₀` из пика и ширины линии.
* `shift_broadening_coupling_law` / `shift_broadening_eq_gamma0_sq_phi_quartic` — жёсткая связь сдвига частоты и уширения линии `δ_ω (ω_std + ω_HMNS) = γ₀² (φ⁴ - 1)`, позволяющая отделить конформную вязкость от смягчения ядерного уравнения состояния.

---

## Layer 3: Когерентный байесовский стекинг и детекторы 3-го поколения (ET)

### `Layer3_CoherentGW/CoherentStackingBayes.lean`
* `coherentSNR_le_incoherentSNR` — неравенство Коши — Буняковского в `EuclideanSpace ℝ (Fin N)`.
* `coherentSNR_uniform_scaling` / `coherent_beats_incoherent_power_excess` — выигрыш когерентного стекинга `SNR_coh = √N · ρ₀`.
* `jointLogBayes_eq_sum` / `jointLogBayes_exceeds_cutoff_of_log_lb` — аддитивность логарифма фактора Байеса по независимым событиям и критерий пересечения порога обнаружения.
* `dephasedLogBayesIncrement_bounds` — двусторонние оценки деградации сигнала при гауссовском фазовом джиттере `Δ ln B_eff(σ_φ) = Δ ln B₀ e^{-σ_φ²}`.
* `witness_et_min_stacked_events` / `witness_et_dephased_min_events` — верификация порога Einstein Telescope (`Δ ln B₀ = 0.0695`, порог `5.0`): `N_min = 72` при выровненной фазе и `N = 96` при сильном джиттере `σ_φ = 0.5 рад`.

### `Layer3_CoherentGW/PhaseInvariantStacking.lean`
* `analyticEnvelope_phase_invariant` / `phaseAlignedRe_recovers_amplitude` — инвариантность гильбертовой квадратурной огибающей `|z_i| = A_i` относительно неизвестной фазы слияния `φ_i`.
* `hilbert_aligned_stacking_recovers_sqrtN` — полное восстановление когерентного усиления `√N · ρ₀` и порога `N_min = 72` после гильбертова выравнивания фаз.

---

## Cross-Layer Bridge (`RelativisticVortexGW/Bridge.lean`)
* `resonant_peak_scaling_by_phiSq` — связка масштабирования вязкости (Layer 1) с подавлением резонансного пика HMNS (Layer 2): `L_peak(γ_eff) = L_peak(γ₀) / φ²`.
* `coherent_stacking_overcomes_damping_and_jitter` — сквозная теорема восстановления (Layer 1 → Layer 2 → Layer 3): когерентный стекинг `N` событий преодолевает одновременно конформное затухание `1/φ²` и фазовый джиттер `e^{-σ_φ²/2}` при условии `φ⁴ < N (1 - σ_φ²/2)²`.
* `witness_cross_layer_recovery` — сквозной свидетель при `κ = 1/3`, `φ² = 4/3`, `σ_φ = 0.5`, `N = 3`.
