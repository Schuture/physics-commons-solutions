/-! Statement-only review of the extra standard constants. -/
def scan (src : Array ConstantInfo) (env : Lean.Environment) : IO Unit := do
  let m : Clone.Map := src.foldl (fun a i => a.insert i.name i) {}
  let mut todo ← listNames "targets"
  -- exposeFixed is new. Its type uses the same constants as FixedOn.dimension
  -- together with CubicInput.spacing, both included in the scan.
  unless todo[0]! == `CubicInput.exposeFixed do throw (IO.userError "Unexpected list")
  todo := todo.eraseIdx! 0
  todo := todo ++ (← listNames "definitions") ++ (← listNames "original")
  let expected := todo.toList.foldl (fun (a : NameSet) n => a.insert n) {}
  let mut seen : NameSet := {}
  let mut matched := 0
  let mut unexpanded := 0
  let mut errors := 0
  let standardOut ← IO.FS.Handle.mk "standard.txt" .write
  let customOut ← IO.FS.Handle.mk "opaque.txt" .write
  while !todo.isEmpty do
    let n := todo.back!
    todo := todo.pop
    if seen.contains n then continue
    seen := seen.insert n
    let some d := m[n]? | throw (IO.userError s!"Missing {n}")
    if [`Cubic, `CubicInput, `QFTModel, `QFTInfra, `ConstructiveQFT, `UniqueCFT].any (·.isPrefixOf n) then
      if expected.contains n then
        todo := todo ++ atInterface d
      else
        unexpanded := unexpanded + 1
        customOut.putStrLn s!"{n}"
      continue
    todo := todo ++ atInterface d
    if let some ref := env.toKernelEnv.find? n then
      if standardMatch d ref then
        matched := matched+1
        standardOut.putStrLn s!"{n}"
      else
        IO.println s!"Different {n}"
        errors := errors+1
    else
      IO.println s!"Unknown {n}"
      errors := errors+1
  IO.println s!"Native matches {matched}, additional unexpanded constants {unexpanded}, errors {errors}"
  if errors != 0 then throw (IO.userError "Inspect differences above")

unsafe def main (args : List String) : IO Unit := do
  initSearchPath (← findSysroot)
  let (data,_) ← readModuleData "power.bin"
  let mods : Array Import := args.toArray.map fun s => {module := s.toName}
  Lean.withImportModules mods {} fun env => scan data.constants env
