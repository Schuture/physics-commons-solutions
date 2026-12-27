/-!
Append to Direct.lean above its main. Retarget the last elimination
of CubicInput.direct, making the intermediate fixed law accessible to a
caller. All output of this transformation must pass the kernel.
-/
def beforeDimension (n : Nat) (e : Expr) : Expr :=
  match n with
  | 0 => mkApp (mkBVar 7) (mkBVar 6)
  | 5 => beforeDimension 4 (e.bindingBody!.instantiate1 (mkConst `CubicInput.spacing))
  | k+1 => .forallE e.bindingName! e.bindingDomain! (beforeDimension k e.bindingBody!) .default

partial def redirect (valProj : Expr) (bs : List Name) (e : Expr) : Expr := Id.run do
  let d := bs.length
  if e.isAppOfArity `CubicInput.DiagonalLimits 1 then
    return mkApp (mkBVar (d+1)) e.appArg!.appArg!
  if e.isAppOfArity `CubicInput.discrete_of_full 4 then
    let a := e.getAppArgs
    let ν := a[0]!
    let p := a[1]!
    let μ := a[2]!
    let G := mkApp3 (mkConst `UniqueCFT.AngularSelection.equality) ν (mkBVar (bs.idxOf `s)) p
    let ht := mkAppN (mkConst `QFTModel.Ising3D.QuantumFieldTheory.IsFullScalingLimit.isSubsequentialScalingLimit)
      #[valProj.instantiateRev #[ν,p,μ],p,μ,mkConst `CubicInput.spacing,a[3]!,mkConst `CubicInput.mesh]
    return mkAppN (mkBVar d) #[ν,p,μ,G,mkBVar (bs.idxOf `hf),ht,mkBVar 0]
  let names := e.getUsedConstants
  unless names.contains `CubicInput.DiagonalLimits || names.contains `CubicInput.discrete_of_full do return e
  let r := redirect valProj bs
  match e with
  | .app f a => return mkApp (r f) (r a)
  | .lam n t b i => return .lam n (r t) (redirect valProj (n::bs) b) i
  | .forallE n t b i => return .forallE n (r t) (redirect valProj (n::bs) b) i
  | .letE n t v b i => return .letE n (r t) (r v) (redirect valProj (n::bs) b) i
  | .proj n i v => return .proj n i (r v)
  | .mdata a b => return .mdata a (r b)
  | _ => return e

def extend (src : Array ConstantInfo) : IO (Array ConstantInfo) := do
  let m := asMap src
  let .thmInfo v := m[`CubicInput.direct]! | throw (IO.userError "Missing direct")
  let vt := m[`CubicInput.discrete_of_full]!.type
  let proj := vt.bindingBody!.bindingBody!.bindingBody!.bindingDomain!.getAppArgs[0]!
  let cont := beforeDimension 8 m[`UniqueCFT.FixedOn.dimension]!.type
  let predT := mkForall `state .default v.type.bindingDomain! (mkSort .zero)
  let t := mkForall `P .default predT (mkForall `k .default cont
    (mkForall `ν .default v.type.bindingDomain! (mkApp (mkBVar 2) (mkBVar 0))))
  let pf := mkLambda `P .default predT (mkLambda `k .default cont (redirect proj [] v.value))
  let name := `CubicInput.exposeFixed
  let ci := ConstantInfo.thmInfo {v with name := name, type := t, value := pf, all := [name]}
  IO.println s!"Proposed {showExpr m [] t}"
  IO.FS.writeFile "replacement.txt" (showExpr m [] pf)
  return src.push ci

unsafe def main (args : List String) : IO Unit := do
  let (data,_) ← readModuleData "power.bin"
  let src ← extend data.constants
  let targets ← listNames "targets"
  let defs ← listNames "definitions"
  if args == ["--show"] then writeExpressions (asMap src) (targets ++ defs)
  else direct src targets defs true
