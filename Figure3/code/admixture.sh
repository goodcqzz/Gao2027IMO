#!/bin/bash
file=$1
file=${file%.vcf*}
file=${file##*/}
start_time=`date +%s`  #定义脚本运行的开始时间
if [ ! -d 01.results ]
then
	echo "Make dir 01.results"
	mkdir 01.results
	cd 01.results
	re=$(pwd ./)
	cd ../
else
	echo "Output 01.results"
	cd 01.results
        re=$(pwd ./)
        cd ../
fi
tmp_fifofile="./$$.fifo"
mkfifo $tmp_fifofile   # 新建一个FIFO类型的文件
exec 6<>$tmp_fifofile  # 将FD6指向FIFO类型
rm $tmp_fifofile  #删也可以，

thread_num=5 #定义最大线程数
echo "Get ${file}.bed flie"
plink --vcf ${1} --make-bed --keep-allele-order --chr-set 39 --allow-extra-chr --out ${file}
#根据线程总数量设置令牌个数
#事实上就是在fd6中放置了$thread_num个回车符
for ((i=0; i< ${thread_num};i++));do
    echo
done >&6
 echo "${file}"
for i in $(seq ${2})
do
 read -u6
 {
  echo ${i}
  admixture --cv ${file}.bed ${i} -j1  >> ${file}.cvlog.txt
  echo >&6
 } &
done
wait
grep "CV" ${file}.cvlog.txt > ${file}.cverror.txt
cat ${file}.cverror.txt |cut -d "=" -f 2 |sed 's/): /\t/g' |sed '1i K\tCV' >${file}.CVerror.txt
cat ${file}.fam |awk '{OFS="\t"}{print $2,$1}' > pop.sort
mv *.Q *.P pop.sort ${file}.CVerror.txt ${re}
stop_time=`date +%s` # 定义脚本运行的结束时间
echo "TIME:`expr $stop_time - $start_time`" # 输出脚本运行时间
exec 6>&- # 关闭FD6
echo "over" # 表示脚本运行结束
