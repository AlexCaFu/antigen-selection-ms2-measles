#!/usr/bin/env python3
"""Homolog-set depth and UniProt vintage for the two scored measles proteins.

Supports the pretraining-exposure statement in manuscript section 2.7 and bounds
the applicability of the shallow-homolog caveat cited in the Discussion.

This is a dated observation against a live service, not a reproducible
computation: UniRef cluster sizes change as the database grows. The recorded
result is results/uniref_depth.json, retrieved 2026-12-30, and it is verified by
checksum rather than regenerated, on the same footing as results/literature_search.json.

Requests issued (UniProt REST, rest.uniprot.org):
  GET /uniprotkb/search?query=taxonomy_id:11234 AND reviewed:true
      &fields=accession,protein_name,organism_name,length,date_created
  GET /uniref/search?query=uniprot_id:{accession}            for P08362 and P69353
  GET /uniprotkb/search?query=taxonomy_id:11234 AND protein_name:"{name}"&format=list&size=500

taxonomy_id is used rather than organism_id because the reviewed measles entries
are filed under strain-level child taxa, not under 11234 itself; organism_id
returns an empty table.

The name-matched entry count for hemagglutinin reaches the service cap of 500 and
is recorded as censored. It is reported as "at least 500" and no uncensored value
is inferred from it.

UniProt data are licensed CC BY 4.0.
"""
QUERIES = {
    "reviewed_entries": ("/uniprotkb/search",
        {"query": "taxonomy_id:11234 AND reviewed:true", "format": "tsv", "size": 60,
         "fields": "accession,protein_name,organism_name,length,date_created"}),
    "uniref_clusters": ("/uniref/search",
        {"query": "uniprot_id:{accession}", "format": "json", "size": 10}),
    "entry_counts": ("/uniprotkb/search",
        {"query": 'taxonomy_id:11234 AND protein_name:"{name}"', "format": "list", "size": 500}),
}
ACCESSIONS = {"hemagglutinin": "P08362", "fusion_glycoprotein_F0": "P69353"}

if __name__ == "__main__":
    raise SystemExit(
        "Retrieval is not re-run by the verification runner. The recorded result is\n"
        "results/uniref_depth.json, verified by checksum. Re-running this script against\n"
        "the live service will return different cluster sizes as UniRef grows."
    )
