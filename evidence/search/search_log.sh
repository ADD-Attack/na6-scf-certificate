#!/bin/bash
# Re-runs the literature searches behind Section 2 and prints every hit (arXiv listing search; GitHub repository search via gh).
echo "run at $(date -Is)"
for q in "interval+arithmetic+Kohn-Sham" "guaranteed+error+bounds+Kohn-Sham" "practical+error+bounds+plane-wave+electronic+structure" "computer-assisted+proof+density+functional" "a+posteriori+error+self-consistent+field+Kohn-Sham" "Krawczyk+electronic+structure" "interval+Newton+Hartree-Fock" "verified+numerical+computation+Hartree-Fock" "rigorous+enclosure+self-consistent+field" "formal+verification+Lean+quantum+chemistry" "interval+arithmetic+quantum+chemistry" "certified+SCF+convergence+density+matrix"; do
  echo "== arXiv: $q"
  curl -sL -A "Mozilla/5.0 research-client" "https://arxiv.org/search/?query=$q&searchtype=all&abstracts=hide&order=-announced_date_first&size=25" | python3 -c '
import sys,re,html
t=sys.stdin.read(); n=0
for blk in t.split("<li class=\"arxiv-result\">")[1:]:
  i=re.search(r"arxiv.org/abs/([0-9.]+)",blk); ti=re.search(r"<p class=\"title is-5 mathjax\">(.*?)</p>",blk,re.S); n+=1
  print("  ",i.group(1) if i else "?", html.unescape(re.sub(r"<.*?>|\s+"," ",ti.group(1))).strip()[:120] if ti else "?")
print("   hits:",n)'
  sleep 2
done
for q in "interval arithmetic kohn-sham" "verified self-consistent field" "krawczyk hartree-fock" "rigorous error bound SCF" "interval arithmetic DFT certificate" "verified numerics quantum chemistry" "interval kohn-sham" "certified DFT" "a posteriori kohn-sham" "verified hartree-fock" "interval newton molecule" "DFTK"; do
  echo "== GitHub repos: $q"
  gh search repos "$q" --limit 10 --json fullName,description --jq '.[] | "   \(.fullName) | \((.description // "")[:90])"'
  echo "   (end)"
done
