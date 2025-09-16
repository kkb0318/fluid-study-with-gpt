## Step 1: 1次元定常熱伝導（熱源なし）

### 問題設定
- 長さ10cm（0.1m）の棒
- 左端：1100°C、右端：1000°C
- 熱伝導率 k = 1.0 W/(m·K)（一定）

### 有限体積法での離散化

```
Face[0]  Cell[0]  Face[1]  Cell[1]  Face[2] ... Face[n]
   |-------|-------|-------|-------|
   T_left                          T_right
```

各セルでエネルギーバランス：
```
q_w - q_e = 0  （wは西面、eは東面）
```

では、Rustで実装を始めましょう：

```rust
// src/main.rs
use std::fmt;

/// 1次元メッシュの構造体
struct Mesh1D {
    length: f64,           // 全体の長さ [m]
    n_cells: usize,        // セル数
    dx: f64,               // セル幅 [m]
    cell_centers: Vec<f64>, // セル中心の座標
    face_positions: Vec<f64>, // フェースの座標
}

impl Mesh1D {
    fn new(length: f64, n_cells: usize) -> Self {
        let dx = length / n_cells as f64;
        
        // フェース位置（n_cells + 1個）
        let face_positions: Vec<f64> = (0..=n_cells)
            .map(|i| i as f64 * dx)
            .collect();
        
        // セル中心位置（n_cells個）
        let cell_centers: Vec<f64> = (0..n_cells)
            .map(|i| (i as f64 + 0.5) * dx)
            .collect();
        
        Self {
            length,
            n_cells,
            dx,
            cell_centers,
            face_positions,
        }
    }
}

/// 熱伝導ソルバー
struct HeatConductionSolver {
    mesh: Mesh1D,
    thermal_conductivity: f64,  // 熱伝導率 [W/(m·K)]
    temperatures: Vec<f64>,      // 各セルの温度 [°C]
    t_left: f64,                // 左端境界温度
    t_right: f64,               // 右端境界温度
}

impl HeatConductionSolver {
    fn new(mesh: Mesh1D, k: f64, t_left: f64, t_right: f64) -> Self {
        let n = mesh.n_cells;
        let temperatures = vec![0.0; n]; // 初期値
        
        Self {
            mesh,
            thermal_conductivity: k,
            temperatures,
            t_left,
            t_right,
        }
    }
    
    /// 定常状態を解く
    fn solve_steady_state(&mut self) {
        // ここで方程式系を組み立てて解きます
        // まず、係数行列を作りましょう
        
        let n = self.mesh.n_cells;
        
        // 簡単のため、直接法で解きます
        // Ax = b の形式で、xが温度ベクトル
        
        // TODO: 実装
    }
}

fn main() {
    // 10cm = 0.1mの棒を10セルで分割
    let mesh = Mesh1D::new(0.1, 10);
    
    // ソルバー初期化
    let mut solver = HeatConductionSolver::new(
        mesh,
        1.0,    // k = 1.0 W/(m·K)
        1100.0, // 左端温度
        1000.0, // 右端温度
    );
    
    println!("1D定常熱伝導シミュレーション");
    println!("セル数: {}", solver.mesh.n_cells);
    println!("セル幅: {:.3} mm", solver.mesh.dx * 1000.0);
}
```

### 次のステップ：係数行列の組み立て

#### 熱流束の計算

フーリエの法則より、熱流束 q = -k × (温度勾配)

西面（w）と東面（e）の熱流束：
```
q_w = k × (T_i - T_{i-1}) / dx
```
```
q_e = k × (T_{i+1} - T_{i}) / dx
```

エネルギーバランス：セルに入る熱量 - セルから出る熱量 = 0 （定常状態）

面積Aとすると以下が成り立つ
```
A × q_w - A × q_e = 0
```

したがって

```
-T_{i-1} + 2T_i - T_{i+1} = 0
```

#### 係数行列への組み立て

10セルの例で、行列形式 Ax = b を作ります：

```
内部セル（i=1～8）の場合：
-T_{i-1} + 2T_i - T_{i+1} = 0

境界近傍セル（i=0）の場合：
2T_0 - T_1 = T_left  （左境界温度を右辺へ）

境界近傍セル（i=9）の場合：
-T_8 + 2T_9 = T_right （右境界温度を右辺へ）
```

したがって、
```
|  2  -1   0   0   0   0   0   0   0   0 |   | T_0 |   | T_left  |
| -1   2  -1   0   0   0   0   0   0   0 |   | T_1 |   |    0     |
|  0  -1   2  -1   0   0   0   0   0   0 | * | T_2 | = |    0     |
|  0   0  -1   2  -1   0   0   0   0   0 |   | T_3 |   |    0     |
|  0   0   0  -1   2  -1   0   0   0   0 |   | T_4 |   |    0     |
|  0   0   0   0  -1   2  -1   0   0   0 |   | T_5 |   |    0     |
|  0   0   0   0   0  -1   2  -1   0   0 |   | T_6 |   |    0     |
|  0   0   0   0   0   0  -1   2  -1   0 |   | T_7 |   |    0     |
|  0   0   0   0   0   0   0  -1   2  -1 |   | T_8 |   |    0     |
|  0   0   0   0   0   0   0   0  -1   2 |   | T_9 |   | T_right |
```

補足：境界セルは特別扱いが必要
```
厳密に計算する場合
A * q_w - A * q_e = 0
q_w = k × (T_0 - T_left) / dx/2
q_s = k × (T_1 - T_0) / dx
より、
2(T_0 - T_left) - (T_1 - T_0) = 0
3T_0 - T_1 = 2T_left
ただ、境界の係数が異なる。仮想セル(T_{-1})を仮定し、T_leftと置き換えるという近似をすると
-T_left + 2T_0 - T_1 = 0
物理的により正確なのは最初の方法だが、実装の簡潔さから仮想セル法もよく使われる
```


