
let regex = Re.( seq [(rep1 digit) |> group; set "MIDNSHP=X" |> group] )
let cregex = Re.compile regex

let dedup = ref false
let mapq_cutoff = ref 0
let splice_mode_fname = ref "splice_modes.json"
let input_filename = ref "/dev/stdin"
let output_filename = ref "/dev/stdout"

let anon_fun x = ()

let speclist =
  [
    ("--splice-mode-file", Arg.Set_string splice_mode_fname, "Set splice mode database filename");
    ("-s", Arg.Set_string splice_mode_fname, "");

    ("--input-file", Arg.Set_string input_filename, "Set input file name (default: stdin)");
    ("-i", Arg.Set_string input_filename, "");
    ("--output-file", Arg.Set_string output_filename, "Set output file name (default: stdout)");
    ("-o", Arg.Set_string output_filename, "");

    ("--mapq", Arg.Set_int mapq_cutoff, "Set mapping quality cutoff (default: 0)");
    ("-q", Arg.Set_int mapq_cutoff, "");

    ("--dedup", Arg.Set dedup, "Enable deduplication of reads (default: off)");
    ("-d", Arg.Set dedup, "")
  ]

let () = Arg.parse speclist anon_fun ""

let rec on_target (label, seq, left_bp, right_bp, left_cutoff, right_cutoff) str =
  let parse_cigar_chunks str =
    let results = Re.all cregex str in
    List.map (fun groups -> Re.Group.( (get groups 1 |> int_of_string, String.get (get groups 2) 0) )) results in

  let phred_deasciify ch = Char.code ch - 33 in

  let split = String.split_on_char '\t' str in
  (*let () = print_endline str in*)
  let chr = List.nth split 2 |> (fun x -> if String.starts_with ~prefix:"chr" x then x else "chr" ^ x)
  and lpos = List.nth split 3 |> int_of_string
  and mapq = List.nth split 4 |> int_of_string
  and cigar = List.nth split 5
  and phred = List.nth split 10 in
  let chunks = parse_cigar_chunks cigar in
  let rpos = lpos + List.fold_left (fun acc (n, opcode) -> acc + n) 0 chunks in
  if chr = seq && lpos <= left_bp && mapq >= !mapq_cutoff &&
  (Option.is_none left_cutoff || lpos >= Option.get left_cutoff) &&
  (Option.is_none right_cutoff || rpos <= Option.get right_cutoff) then
    if rpos >= right_bp then
      let avg_phred = (String.fold_left (fun a b -> a + phred_deasciify b) 0 phred) / (String.length phred) in
      Some (chr, lpos, rpos, avg_phred)
    else None
  else None

(* Here's the idea; we only want to ever keep one line in memory at a time, or
   else our program will quickly become a baleen whale.

   So the general idea is read 1 SAM entry -> dispatch to handler -> repeat.

   This potentially sacrifices speed (depending on how good the compiler is
   at optimizing the buffering of IO reads) for memory consumption, but we
   can always manually add in buffering ourselves later. *)

let parse_file db_entry =

  let input_file = open_in !input_filename in

  let output_file =
    match db_entry with
    | (l, s, lb, rb, lc, rc) ->
        open_out (!output_filename ^ "." ^ l ^ ".sam")
  in

  let tuple_printer = function
  | None -> ()
  | Some (chr, lpos, rpos, qual, str) -> Printf.fprintf output_file "%s\n" str in

  let max ((_, _, _, a_qual, _) as a) ((_, _, _, b_qual, _) as b) =
    if a_qual >= b_qual then a else b in

  let rec aux prev_best =
    match input_line input_file with
    | exception End_of_file -> tuple_printer prev_best
    | str ->
      if String.get str 0 = '@' then
        (* Header line, just pass it through *)
        let () = Printf.fprintf output_file "%s\n" str in
        aux prev_best
      else
        begin
          match on_target db_entry str with
          (* The reads are sorted by start position, but it's unclear if a sequence
             of reads with the same start position could have nonmonotone stop
             positions. So we just skip those lines and keep our running best *)
          | None -> aux prev_best
          | Some (chr, lpos, rpos, avg_phred) ->
            begin
              match prev_best with
                | None ->
                  aux (Some (chr, lpos, rpos, avg_phred, str))
                | Some ((b_chr, b_lpos, b_rpos, b_avg_phred, b_str) as b) ->
                  if (chr, lpos, rpos) = (b_chr, b_lpos, b_rpos) then
                    aux (Some (max b (chr, lpos, rpos, avg_phred, str)))
                  else
                    let () = tuple_printer prev_best in
                    aux None
            end
          end in

  let rec dup_aux () =
    match input_line input_file with
    | exception End_of_file -> ()
    | str ->
        if String.get str 0 = '@' then
          let () = Printf.fprintf output_file "%s\n" str in
          dup_aux ()
        else
          begin
            match on_target db_entry str with
            | None -> dup_aux ()
            | Some (_, _, _, _) ->
                let () = Printf.fprintf output_file "%s\n" str in
                dup_aux ()
          end
  in
  if !dedup then aux None else dup_aux ()

let parse_splice_mode_file fname =
  (* TODO: handle match failures *)
  let json_obj_to_tuple obj =
    Yojson.Safe.Util.(
    let access k conv = member k obj |> conv in
    (
      access "mode" to_string,
      access "seq" to_string,
      access "left_bp" to_int,
      access "right_bp" to_int,
      access "left_cutoff" to_int_option,
      access "right_cutoff" to_int_option
    ))
    in
  let ic = open_in fname in
  let open Yojson.Safe in
  let j = from_channel ic |> Util.to_list in
  List.rev_map json_obj_to_tuple j

let () =
  let db = parse_splice_mode_file !splice_mode_fname in
  List.iter parse_file db
