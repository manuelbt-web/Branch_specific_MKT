# TriticeaeExpDB GO tool: cut-offs at 1 = full table; BH; all ontologies
for f in lists/*.txt; do n=$(basename $f .txt); case $n in *speltoides*) s=asp;; *) s=ta;; esac
curl -sL -m 500 -F "species=$s" -F "gene_list=<$f" -F pvalueCutoff=1 -F qvalueCutoff=1 -F ontology=all -F Multi=BH -F Category=15 -o raw/$n.html -w "$n %{http_code} %{size_download}\n" https://triticeaeexpdb.cn/go_result.php; sleep 2; done
