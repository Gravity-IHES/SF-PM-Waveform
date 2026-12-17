(* Shared by the waveform and the factorized remainder. Each file holds
   three groups of exact rows for one mode. Reassemble group by group
   to preserve the original row numbers used by the PN transformation. *)
Module[{dir = DirectoryName[ExpandFileName[$InputFileName]], files, parts},
  files = Table[FileNameJoin[{dir, "6PM_m" <> ToString[m] <> ".m"}], {m, 0, 2}];
  parts = Get /@ files;
  If[!And @@ MapThread[
      Function[{groups, counts}, ListQ[groups] && Length[groups] == 3 &&
        (Length /@ groups) === counts],
      {parts, {{24,174,1598}, {24,174,1616}, {24,174,1616}}}],
    Return[$Failed]];
  Join @@ Table[Join @@ parts[[All, k]], {k, 3}]
]
