
for f in  ../../geo/*RR*
do
    root=`basename $f`
    root=`echo $root | sed 's#.sralite.1##g' | sed 's#.sra##g'` # Sometimes fasterq-dump cuts the name, sometimes not; 
    t1=`echo $root.fastq.gz`
    t2=`echo $root.1.fastq.gz`
    t3=`echo $root\_1.fastq.gz`
    t4=`echo $root\_2.fastq.gz`
    t5=`echo $root.1_1.fastq.gz`
    echo $t1 $t2 $t3 $t4 
    if [ ! -f $t1 ] && [ ! -f $t2 ] && [ ! -f $t3 ] && [ ! -f $t4 ] && [ ! -f $t5 ]
    then 
        echo $f $root
        sbatch -J ufq.$root --export=ALL,inp=$f,name=$root ufq.slurm
        sleep 1
    fi
done

