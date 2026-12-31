import Std

-- Generated from controlled English golden fixtures; no unrestricted input executes.

example : (decide ((0 : Int) = (0 : Int))) = true := by decide
example : (decide ((-999999 : Int) < (-999999 : Int))) = false := by decide
example : (decide ((-999999 : Int) ≤ (999999 : Int))) = true := by decide
example : (([(1 : Int), (2 : Int)] : List Int).all (fun v_x => (decide (v_x < (2 : Int))))) = false := by decide
example : (([(1 : Int), (2 : Int)] : List Int).any (fun v_x => (decide (v_x = (2 : Int))))) = true := by decide
example : (([(0 : Int), (1 : Int)] : List Int).all (fun v_x => (([(0 : Int), (1 : Int)] : List Int).any (fun v_y => (decide (v_x = v_y)))))) = true := by decide
example : (([(0 : Int), (1 : Int)] : List Int).any (fun v_y => (([(0 : Int), (1 : Int)] : List Int).all (fun v_x => (decide (v_x = v_y)))))) = false := by decide
example : (([] : List Int).all (fun v_x => (decide (v_x = (1 : Int))))) = true := by decide
example : (([] : List Int).any (fun v_x => (decide (v_x = (1 : Int))))) = false := by decide
example : (!(([(0 : Int), (1 : Int)] : List Int).all (fun v_x => (decide (v_x = (0 : Int)))))) = true := by decide
example : (([(0 : Int), (1 : Int)] : List Int).any (fun v_x => (!(decide (v_x = (0 : Int)))))) = true := by decide
example : ((!(([(0 : Int), (1 : Int)] : List Int).all (fun v_x => (decide (v_x = (0 : Int)))))) || (decide ((0 : Int) = (1 : Int)))) = true := by decide
example : ((([(0 : Int), (1 : Int)] : List Int).all (fun v_x => (decide (v_x ≤ (1 : Int))))) && (([(-1 : Int), (1 : Int)] : List Int).any (fun v_y => (decide (v_y < (0 : Int)))))) = true := by decide
example : ((decide ((1 : Int) = (2 : Int))) || (decide ((2 : Int) = (3 : Int)))) = false := by decide
example : ((!(decide ((1 : Int) = (2 : Int)))) && (decide ((2 : Int) ≤ (2 : Int)))) = true := by decide
example : ((!(([(1 : Int), (2 : Int)] : List Int).all (fun v_x => (decide (v_x ≤ (2 : Int)))))) || (!(decide ((2 : Int) < (1 : Int))))) = true := by decide
example : ((!(decide ((1 : Int) = (1 : Int)))) || (decide ((1 : Int) = (2 : Int)))) = false := by decide
example : (([(-2 : Int), (2 : Int)] : List Int).all (fun v_x => (([(-2 : Int), (2 : Int)] : List Int).all (fun v_y => (([(-2 : Int), (2 : Int)] : List Int).any (fun v_z => ((decide (v_x = v_z)) && (decide (v_y ≤ (2 : Int)))))))))) = true := by decide
example : (([(-2 : Int), (2 : Int)] : List Int).all (fun v_x => (([(-2 : Int), (2 : Int)] : List Int).any (fun v_y => (([(-2 : Int), (2 : Int)] : List Int).all (fun v_z => (([(-2 : Int), (2 : Int)] : List Int).any (fun v_w => ((decide (v_x = v_y)) && (decide (v_z = v_w))))))))))) = true := by decide
example : (!(([(1 : Int), (2 : Int)] : List Int).any (fun v_x => (decide (v_x = (1 : Int)))))) = false := by decide
example : (([(1 : Int), (2 : Int)] : List Int).any (fun v_x => ((decide (v_x = (1 : Int))) || (!(decide (v_x = (2 : Int))))))) = true := by decide
example : (([(0 : Int), (1 : Int)] : List Int).all (fun v_x => ((!(decide (v_x = (0 : Int)))) || (decide ((0 : Int) = (1 : Int)))))) = false := by decide
example : ((([(0 : Int), (1 : Int)] : List Int).any (fun v_x => (decide (v_x = (0 : Int))))) || (([(0 : Int), (1 : Int)] : List Int).all (fun v_y => (decide (v_y = (0 : Int)))))) = true := by decide
example : (([(0 : Int), (1 : Int)] : List Int).all (fun v_x => ((([(0 : Int), (1 : Int)] : List Int).any (fun v_y => (decide (v_x = v_y)))) && (!(decide (v_x = (0 : Int))))))) = false := by decide
example : ((!(([(0 : Int), (1 : Int)] : List Int).any (fun v_y => (([(0 : Int), (1 : Int)] : List Int).all (fun v_x => (decide (v_x = v_y))))))) || (([(0 : Int), (1 : Int)] : List Int).all (fun v_z => (decide (v_z = (0 : Int)))))) = true := by decide
