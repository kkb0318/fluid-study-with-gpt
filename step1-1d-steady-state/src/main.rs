use nalgebra::{DMatrix, DVector, RealField};
use std::fmt;

/// 1次元メッシュ
#[derive(Debug)]
struct Mesh1D {
    length: f64,              // 全体の長さ [m]
    n_cells: usize,           // セル数
    dx: f64,                  // セル幅 [m]
    cell_centers: Vec<f64>,   // セル中心座標
    face_positions: Vec<f64>, // フェイス座標
}

impl Mesh1D {
    // コンストラクタ
    fn new(length: f64, n_cells: usize) -> Self {
        let dx = length / n_cells as f64;
        let face_positions = (0..=n_cells).map(|i| i as f64 * dx).collect();
        let cell_centers = (0..n_cells).map(|i| (i as f64 + 0.5) * dx).collect();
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
    mesh: Mesh1D,              // 1次元メッシュ
    thermal_conductivity: f64, // 熱伝導率 [W/(m·K)]
    temperatures: Vec<f64>,    // 各セルの温度 [°C]
    t_left: f64,               // 左端境界温度
    t_right: f64,              // 右端境界温度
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
    /// 係数行列とRHSベクトルを構築 (仮想セル法)
    fn build_system(&self) -> (DMatrix<f64>, DVector<f64>) {
        let n = self.mesh.n_cells;
        let mut a = DMatrix::<f64>::zeros(n, n);
        let mut b = DVector::<f64>::zeros(n);

        // 係数 k/dx は共通のため方程式から消去

        // 左境界隣接セル（i=0）
        // 仮想セル法: -T_{-1} + 2T_0 - T_1 = 0
        // T_{-1} = T_left として: 2T_0 - T_1 = T_left
        a[(0, 0)] = 2.0;
        a[(0, 1)] = -1.0;
        b[0] = self.t_left;

        for i in 1..n - 1 {
            a[(i, i - 1)] = -1.0;
            a[(i, i)] = 2.0;
            a[(i, i + 1)] = -1.0;
            b[i] = 0.0; // 内部セルのRHSは0
        }

        // 右境界隣接セル（i=n-1）
        a[(n - 1, n - 2)] = -1.0;
        a[(n - 1, n - 1)] = 2.0;
        b[n - 1] = self.t_right;
        (a, b)
    }

    fn solve_steady_state(&mut self) {
        let n = self.mesh.n_cells;
        let (a, b) = self.build_system();

        match a.lu().solve(&b) {
            Some(solution) => {
                self.temperatures = solution.iter().cloned().collect();
                println!("✓ 収束しました");
            }
            None => panic!("線形方程式の解が見つかりません"),
        }
    }

    /// 解析解との比較
    fn analytical_solution(&self, x: f64) -> f64 {
        self.t_left + (self.t_right - self.t_left) * (x / self.mesh.length)
    }

    fn calculate_error(&self) -> (f64, f64) {
        let mut max_error = 0.0;
        let mut rms_error = 0.0;

        for (i, &t_numerical) in self.temperatures.iter().enumerate() {
            let x = self.mesh.cell_centers[i];
            let t_analytical = self.analytical_solution(x);
            let error = (t_numerical - t_analytical).abs();
            max_error = max_error.max(error);
            rms_error += error * error;
        }
        rms_error = (rms_error / self.mesh.n_cells as f64).sqrt();
        (max_error, rms_error)
    }

    /// 結果の表示
    fn print_results(&self) {
        println!("\n=== 計算結果 ===");
        println!("位置[mm]\t数値解[°C]\t解析解[°C]\t誤差[°C]");
        println!("-------\t---------\t---------\t--------");

        for (i, &t_numerical) in self.temperatures.iter().enumerate() {
            let x = self.mesh.cell_centers[i];
            let t_analytical = self.analytical_solution(x);
            let error = t_numerical - t_analytical;

            println!(
                "{:.1}\t\t{:.2}\t\t{:.2}\t\t{:+.3}",
                x * 1000.0,
                t_numerical,
                t_analytical,
                error
            );
        }

        let (max_err, rms_err) = self.calculate_error();
        println!("\n最大誤差: {:.6} °C", max_err);
        println!("RMS誤差: {:.6} °C", rms_err);
    }

    fn calculate_heat_flux(&self) -> Vec<f64> {
        // 熱流束 q = -k * (T_right - T_left) / dx
        let n = self.mesh.n_cells;
        let mut fluxes = vec![0.0; n + 1]; // faceでの熱流束
        fluxes[0] =
            2.0 * self.thermal_conductivity * (self.temperatures[0] - self.t_left) / self.mesh.dx; // 左境界
        for i in 1..n {
            fluxes[i] =
                self.thermal_conductivity * (self.temperatures[i] - self.temperatures[i - 1])
        }
        fluxes[n] = 2.0 * self.thermal_conductivity * (self.t_right - self.temperatures[n - 1])
            / self.mesh.dx; // 右境界
        fluxes
    }
}

fn main() {
    println!("=== 1次元定常熱伝導シミュレーション（有限体積法） ===\n");

    // パラメータ設定
    let length = 0.1; // 10cm = 0.1m
    let n_cells = 10;
    let k = 1.0; // W/(m·K)
    let t_left = 1100.0; // °C
    let t_right = 1000.0; // °C

    // メッシュ生成
    let mesh = Mesh1D::new(length, n_cells);
    println!("メッシュ情報:");
    println!("  全長: {} mm", length * 1000.0);
    println!("  セル数: {}", n_cells);
    println!("  セル幅: {:.2} mm", mesh.dx * 1000.0);

    let mut solver = HeatConductionSolver::new(
        mesh, 1.0,     // k = 1.0 W/(m·K)
        t_left,  // 左端温度
        t_right, // 右端温度
    );

    println!("\n境界条件:");
    println!("  左端温度: {} °C", t_left);
    println!("  右端温度: {} °C", t_right);
    println!("  熱伝導率: {} W/(m·K)", k);

    println!("\n計算実行中...");
    solver.solve_steady_state();
    solver.print_results();
    // 熱流束の確認（保存則のチェック）
    let fluxes = solver.calculate_heat_flux();
    println!("\n=== 熱流束の確認 ===");
    println!("左境界: {:.4} W/m²", fluxes[0]);
    println!("右境界: {:.4} W/m²", fluxes[n_cells]);
    println!(
        "差: {:.6} W/m² (ゼロに近いはず)",
        (fluxes[0] - fluxes[n_cells]).abs()
    );
}
