head -n 20 calib_samples.dat > calib_head.txt
tail -n 15 calib_samples.dat > calib_tail.txt
cat calib_head.txt calib_tail.txt > calib_both.txt
