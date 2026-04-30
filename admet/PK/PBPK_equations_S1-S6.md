# Eq. S1–S6 Ordinary Differential Equations of Whole-Body PBPK Model

---

## Eq. S1. Aorta

$$V_{aorta} \frac{dC_{aorta}}{dt} = Q_{lung} \cdot C_{v,lung} - Q_{aorta} \cdot C_{aorta}$$

**文字表示：**

V_aorta * dC_aorta/dt = Q_lung * C_v,lung - Q_aorta * C_aorta

---

## Eq. S2. Venous

$$V_{venous} \frac{dC_{venous}}{dt} =
Q_{brain} \cdot C_{v,brain} + Q_{heart} \cdot C_{v,heart}
+ Q_{hep} \cdot C_{v,liver} + Q_{kidney} \cdot C_{v,kidney}
+ Q_{muscle} \cdot C_{v,muscle} + Q_{bone} \cdot C_{v,bone}
+ Q_{fat} \cdot C_{v,fat} + Q_{other} \cdot C_{v,other}
- Q_{venous} \cdot C_{venous}$$

其中：

$$Q_{hep} = Q_{liver} + Q_{spleen} + Q_{stomach} + Q_{intestine}$$

**文字表示：**

V_venous * dC_venous/dt =
    Q_brain * C_v,brain + Q_heart  * C_v,heart
  + Q_hep   * C_v,liver + Q_kidney * C_v,kidney
  + Q_muscle * C_v,muscle + Q_bone * C_v,bone
  + Q_fat   * C_v,fat   + Q_other * C_v,other
  - Q_venous * C_venous

Q_hep = Q_liver + Q_spleen + Q_stomach + Q_intestine

---

## Eq. S3. General Permeability-Limited Model Equations

**Vascular sub-compartment:**

$$V_{v,i} \frac{dC_{v,i}}{dt} = Q_i (C_{aorta} - C_{v,i}) - f_u \cdot PS_i \left( C_{v,i} - \frac{C_{e,i}}{PC_i} \right)$$

**Extravascular sub-compartment:**

$$V_{e,i} \frac{dC_{e,i}}{dt} = f_u \cdot PS_i \left( C_{v,i} - \frac{C_{e,i}}{PC_i} \right)$$

**文字表示：**

V_v,i * dC_v,i/dt = Q_i * (C_aorta - C_v,i)
                  - f_u * PS_i * (C_v,i - C_e,i / PC_i)

V_e,i * dC_e,i/dt = f_u * PS_i * (C_v,i - C_e,i / PC_i)

---

## Eq. S4. Lung

**Vascular sub-compartment:**

$$V_{v,lung} \frac{dC_{v,lung}}{dt} = Q_{lung} (C_{venous} - C_{v,lung}) - f_u \cdot PS_{lung} \left( C_{v,lung} - \frac{C_{e,lung}}{PC_{lung}} \right)$$

**Extravascular sub-compartment:**

$$V_{e,lung} \frac{dC_{e,lung}}{dt} = f_u \cdot PS_{lung} \left( C_{v,lung} - \frac{C_{e,lung}}{PC_{lung}} \right)$$

**文字表示：**

V_v,lung * dC_v,lung/dt = Q_lung * (C_venous - C_v,lung)
                        - f_u * PS_lung * (C_v,lung - C_e,lung / PC_lung)

V_e,lung * dC_e,lung/dt = f_u * PS_lung * (C_v,lung - C_e,lung / PC_lung)

---

## Eq. S5. Kidney

**Vascular sub-compartment（含腎清除）：**

$$V_{v,kidney} \frac{dC_{v,kidney}}{dt} = Q_{kidney} (C_{aorta} - C_{v,kidney}) - f_u \cdot PS_{kidney} \left( C_{v,kidney} - \frac{C_{e,kidney}}{PC_{kidney}} \right) - CL_{renal} \cdot C_{v,kidney}$$

**Extravascular sub-compartment:**

$$V_{e,kidney} \frac{dC_{e,kidney}}{dt} = f_u \cdot PS_{kidney} \left( C_{v,kidney} - \frac{C_{e,kidney}}{PC_{kidney}} \right)$$

**文字表示：**

V_v,kidney * dC_v,kidney/dt = Q_kidney * (C_aorta - C_v,kidney)
                             - f_u * PS_kidney * (C_v,kidney - C_e,kidney / PC_kidney)
                             - CL_renal * C_v,kidney

V_e,kidney * dC_e,kidney/dt = f_u * PS_kidney * (C_v,kidney - C_e,kidney / PC_kidney)

---

## Eq. S6. Liver

**Vascular sub-compartment（門脈輸入 + 肝動脈輸入）：**

$$V_{v,liver} \frac{dC_{v,liver}}{dt} =
Q_{liver} \cdot C_{aorta} + Q_{spleen} \cdot C_{v,spleen}
+ Q_{stomach} \cdot C_{v,stomach} + Q_{intestine} \cdot C_{v,intestine}
- Q_{hep} \cdot C_{v,liver} - f_u \cdot PS_{liver} \left( C_{v,liver} - \frac{C_{e,liver}}{PC_{liver}} \right)$$

**Extravascular sub-compartment:**

$$V_{e,liver} \frac{dC_{e,liver}}{dt} = f_u \cdot PS_{liver} \left( C_{v,liver} - \frac{C_{e,liver}}{PC_{liver}} \right)$$

**文字表示：**

V_v,liver * dC_v,liver/dt =
    Q_liver   * C_aorta      + Q_spleen   * C_v,spleen
  + Q_stomach * C_v,stomach  + Q_intestine * C_v,intestine
  - Q_hep     * C_v,liver
  - f_u * PS_liver * (C_v,liver - C_e,liver / PC_liver)

V_e,liver * dC_e,liver/dt = f_u * PS_liver * (C_v,liver - C_e,liver / PC_liver)

---

## 符號說明（Symbol Definitions）

| 符號 | 定義 |
|------|------|
| C_v,i | 組織 i 血管隔室中探針濃度 (Concentration of probe in the vascular sub-compartment of tissue i) |
| C_e,i | 組織 i 血管外隔室中探針濃度 (Concentration of probe in the extravascular sub-compartment of tissue i) |
| V_v,i | 組織 i 血管體積 (Vascular volume of tissue i) |
| V_e,i | 組織 i 血管外體積 (Extravascular volume of tissue i) |
| Q_i   | 組織 i 血流量 (Blood flow to tissue i) |
| f_u   | 全血中游離分率 (Fraction unbound in whole blood) |
| PS_i  | 組織 i 通透性-表面積乘積 (Permeability surface area product for tissue i) |
| PC_i  | 組織 i 組織/血液分配係數 (Tissue/blood partition coefficient of tissue i) |
| CL_renal | 腎清除率 (Renal clearance) |
