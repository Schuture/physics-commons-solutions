import CloneCore

/-!
Dump the exact expressions using Lean's basic Expr printer.
Also give a reading aid eliding implicit arguments without executing code from the export.
The raw expressions take precedence over the reading aid.
-/
open Lean

def shortName (n : Name) : String :=
  ((((n.toString.replace "ConstructiveQFT.Model.Ising3D.ScalingLimit." "SL.").replace
     "CubicInput.Collar." "C.").replace "Cubic.Window." "W.").replace
     "Cubic.Spatial." "B.").replace "Cubic.Plus." "P."

def namer (n : Name) (p : List String) : String := Id.run do
  let mut name := n.eraseMacroScopes.toString
  if n.isAnonymous || name == "_" || name == "«_»" then name := "x"
  let nm := name
  let mut i := 0
  for _ in [:p.length+1] do
    if !p.contains name then return name
    i := i+1
    name := nm ++ toString i
  return name

def visible (m : Clone.Map) (e : Expr) (args : Array Expr) : Array Expr := Id.run do
  let some n := e.constName? | return args
  let some ci := m[n]? | return args
  let mut t := ci.type
  let mut a := #[]
  for x in args do
    match t with
    | .forallE _ _ b info =>
      if info == .default then a := a.push x
      t := b
    | _ => a := a.push x
  return a

partial def showExpr (m : Clone.Map) (p : List String) (e : Expr) : String :=
  let r := showExpr m p
  match e with
  | .const n _ => shortName n
  | .lit (.natVal i) => toString i
  | .lit (.strVal a) => reprStr a
  | .sort _ => if e.isProp then "Prop" else "Type"
  | .bvar i => p[i]?.getD ("#"++toString i)
  | .app .. =>
    let f := e.getAppFn
    let a := visible m f e.getAppArgs
    let fn := r f
    if a.isEmpty then fn else
    let pretty := a.toList.map r
    "(" ++ String.intercalate " " (fn::pretty) ++ ")"
  | .forallE b t e' _ =>
    let n := namer b p
    if e'.hasLooseBVar 0 then
      "(∀ " ++ n ++ " : " ++ r t ++ ", " ++ showExpr m (n::p) e' ++ ")"
    else
      "(" ++ r t ++ " → " ++ showExpr m (n::p) e' ++ ")"
  | .lam b t e' _ =>
    let n := namer b p
    "(fun " ++ n ++ " : " ++ r t ++ " => " ++ showExpr m (n::p) e' ++ ")"
  | .letE b _ v e' _ =>
    let n := namer b p
    "(let " ++ n ++ " := " ++ r v ++ " IN " ++ showExpr m (n::p) e' ++ ")"
  | .mdata _ e' => r e'
  | .proj n i x => "(" ++ shortName n ++ ".field" ++ toString i ++ " " ++ r x ++ ")"
  | _ => toString e

def listNames (file : String) : IO (Array Name) := do
  let strings := (← IO.FS.lines file).filter fun s => !s.isEmpty
  return strings.map String.toName

def writeExpressions (m : Clone.Map) (args : Array Name) : IO Unit := do
  let textOut ← IO.FS.Handle.mk "readable.txt" .write
  let rawOut ← IO.FS.Handle.mk "raw.txt" .write
  let deps ← IO.FS.Handle.mk "deps.txt" .write
  let structureOut ← IO.FS.Handle.mk "inductives.txt" .write
  let mut count := 0
  for n in args do
    let some d := m[n]? | IO.eprintln s!"Not in export {n}"; continue
    count := count+1
    textOut.putStrLn s!"{count}. {n}\n    {showExpr m [] d.type}"
    rawOut.putStrLn s!"{count}. {n}\n    {d.type}"
    deps.putStrLn s!"{n}"
    if let .inductInfo i := d then
      structureOut.putStrLn s!"{count}. {n}, parameters {i.numParams}, indices {i.numIndices}, recursive {i.isRec}"
      for ctor in i.ctors do
        let some (.ctorInfo c) := m[ctor]? | throw (IO.userError s!"Missing constructor {ctor}")
        structureOut.putStrLn s!"    {c.cidx} {c.name} with {c.numFields} fields"
    if let .defnInfo v := d then
      textOut.putStrLn s!" := {showExpr m [] v.value}"
      rawOut.putStrLn s!" := {v.value}"
      deps.putStrLn (toString v.value.getUsedConstants)
    textOut.putStrLn ""
    rawOut.putStrLn ""
  IO.println s!"Listed {count} items"
  if count != args.size then throw (IO.userError "Missing names")

