for cfg in '230000 450000 150000' '230000 440000 140000' '220000 375000 75000'; do
 read -r gap a s <<< "$cfg"
 for t in 30 35; do
 .tmp/try "$gap" "$t" "$a" "$s" 2048 8388608 2 0 10 2000 400000 200
 done
done
