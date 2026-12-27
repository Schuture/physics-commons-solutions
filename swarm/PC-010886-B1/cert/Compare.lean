import Extract

/-!
This second pass inspects the meanings of the mathematical constants in the
interface. It compares them with a native installation of the library
specified in the upstream lake-manifest. It is separate from kernel replay.
-/
open Lean

-- Both are used only at the identities supplied by theorem nos. 10, 11, 15.
def blackbox : NameSet :=
  NameSet.empty.insert `Cubic.spontaneous |>.insert `Cubic.onset

partial def dropMetadata (e : Expr) : Expr :=
  e.replace fun
    | .mdata _ a => some (dropMetadata a)
    | .letE n t v b true =>
      some (.letE n (dropMetadata t) (dropMetadata v) (dropMetadata b) false)
    | _ => none

def same (a b : Expr) : Bool :=
  a == b || dropMetadata a == dropMetadata b

def standardMatch (x y : ConstantInfo) : Bool :=
  x.name == y.name && x.levelParams == y.levelParams && same x.type y.type &&
  match x,y with
  | .thmInfo _, .thmInfo _ => true
  | .opaqueInfo a, .opaqueInfo b => same a.value b.value
  | .defnInfo a, .defnInfo b => same a.value b.value
  | .inductInfo a, .inductInfo b => a == b
  | .ctorInfo a, .ctorInfo b => a == b
  | .recInfo a, .recInfo b => a == b
  | .axiomInfo _, .axiomInfo _ => true
  | .quotInfo a, .quotInfo b => a.kind == b.kind
  | _, _ => false

def atInterface (ci : ConstantInfo) : Array Name :=
  if (blackbox.contains ci.name || ci.isTheorem) then ci.type.getUsedConstants
  else
    let names := ci.getUsedConstantsAsSet.toList.toArray
    match ci with
    | .inductInfo i => names ++ i.all.toArray ++ i.ctors.toArray
    | _ => names

def scan (src : Array ConstantInfo) (env : Lean.Environment) : IO Unit := do
  let m : Clone.Map := src.foldl (fun a i => a.insert i.name i) {}
  let mut todo ← listNames "targets"
  todo := todo ++ (← listNames "definitions")
  let expected := todo.toList.foldl (fun (a : NameSet) n => a.insert n) {}
  todo := todo ++ #[`propext, `Classical.choice, `Quot.sound]
  let mut seen : NameSet := {}
  let mut matched := 0
  let mut other := 0
  let mut unknown := 0
  let mut mismatch := 0
  let standardOut ← IO.FS.Handle.mk "standard.txt" .write
  let customOut ← IO.FS.Handle.mk "interface.txt" .write
  while !todo.isEmpty do
    let n := todo.back!
    todo := todo.pop
    if seen.contains n then continue
    let some d := m[n]? | throw (IO.userError s!"Missing {n}")
    seen := seen.insert n
    todo := todo ++ atInterface d
    if let some ref := env.toKernelEnv.find? n then
      if standardMatch d ref then
        matched := matched+1
        standardOut.putStrLn s!"{n}"
      else
        IO.println s!"Different {n}"
        if mismatch < 5 then
          IO.println s!"Type: {same d.type ref.type}; level params: {d.levelParams == ref.levelParams}"
          if let (some a, some b) := (d.value?, ref.value?) then
            IO.println s!"actual: {a}\nreference: {b}"
        mismatch := mismatch+1
    else if [`Cubic, `CubicInput, `QFTModel, `ConstructiveQFT, `UniqueCFT].any (·.isPrefixOf n) then
      unless expected.contains n do
        throw (IO.userError s!"Missing from expression dump: {n}")
      customOut.putStrLn s!"{n}"
      other := other+1
    else
      IO.println s!"Other {n}"
      unknown := unknown+1
  IO.println s!"Native matches {matched}, Ising declarations {other}, differences {mismatch}, other {unknown}"
  if mismatch != 0 || unknown != 0 || other != expected.toList.length then
    throw (IO.userError "Inspect differences above")

unsafe def main (args : List String) : IO Unit := do
  initSearchPath (← findSysroot)
  let (data,_) ← readModuleData "power.bin"
  let mods : Array Import := args.toArray.map fun s => {module := s.toName}
  Lean.withImportModules mods {} fun env => scan data.constants env
