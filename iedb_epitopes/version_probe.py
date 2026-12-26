# Record the allele vocabulary size of each predictor version that the IEDB
# tools interface accepts, and the refusal of versions it does not. The Methods
# state these counts, so they must trace to a deposited file.
import hashlib, io, json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
PROBES = [("mhci", "netmhcpan_el-4.1"), ("mhci", "netmhcpan_el-4.0"), ("mhci", "netmhcpan_el-4.2"),
          ("mhcii", "netmhciipan_el-4.3"), ("mhcii", "netmhciipan_el-4.1"), ("mhcii", "netmhciipan_el-4.4")]
out = {"generated": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "probes": []}
for tool, method in PROBES:
    url = "https://tools-cluster-interface.iedb.org/tools_api/%s/" % tool
    # species is a valid option for the class I endpoint only; passing it to the
    # class II endpoint is refused with "species is not a valid option", which
    # the first run of this probe mistook for a vocabulary listing.
    args = ["curl", "-sS", "--max-time", "90", "-X", "POST", url,
            "--data-urlencode", "method=%s" % method]
    if tool == "mhci":
        args += ["--data-urlencode", "species=human"]
    r = subprocess.run(args, capture_output=True)
    body = r.stdout.decode("utf8", "replace")
    lines = [l for l in body.split("\n") if l.strip()]
    refused = "Invalid version" in body or "not a valid option" in body
    # The first line is the header "Available allele names:" and is not an
    # allele. The count reported is of allele strings, header excluded.
    header = bool(lines) and lines[0].lower().startswith("available allele")
    n_alleles = (len(lines) - 1) if (header and not refused) else None
    entry = {"tool": tool, "method": method, "curl_status": r.returncode,
             "refused": bool(refused), "lines_returned": len(lines),
             "header_present": header, "n_alleles": n_alleles,
             "body_sha256": hashlib.sha256(body.encode("utf8")).hexdigest(),
             "first_line": lines[0][:120] if lines else ""}
    out["probes"].append(entry)
    print("%-22s lines=%-7d alleles=%-8s refused=%-5s  %s" % (method, len(lines), n_alleles, refused, entry["first_line"][:60]))
    time.sleep(1.0)
json.dump(out, io.open(os.path.join(ROOT, "results", "version_probe.json"), "w", encoding="utf8"), indent=1)
print("\nwritten results/version_probe.json")
