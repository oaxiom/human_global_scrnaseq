
# Aligned.sortedByCoord.out.bam

if compgen -G "../starsolo/*.v1.Aligned.sortedByCoord.out.bam" >/dev/null; then
for f in  ../starsolo/*.v1.Aligned.sortedByCoord.out.bam
do
    root=`basename $f`
    bf=`echo $root | sed -r 's/.v1.Aligned.sortedByCoord.out.bam//g' | sed -r 's/.gz//g'`
    p1=`echo $root`
    tt=`echo $bf.tsv.gz`
    if [ ! -f $tt ]
    then
        echo PE V1 ... $tt 
        sbatch -J tec.$bf --output=$bf.out --export=ALL,inp=$f,out=$bf,white=version1.txt tecount.slurm
        sleep 1
    fi
done
fi

if compgen -G "../starsolo/*.v2.Aligned.sortedByCoord.out.bam" >/dev/null; then
for f in  ../starsolo/*.v2.Aligned.sortedByCoord.out.bam
do
    root=`basename $f`
    bf=`echo $root | sed -r 's/.v2.Aligned.sortedByCoord.out.bam//g' | sed -r 's/.gz//g'`
    p1=`echo $root`
    tt=`echo $bf.tsv.gz`
    if [ ! -f $tt ]
    then
        echo PE V2 ... $tt 
        sbatch -J tec.$bf --output=$bf.out --export=ALL,inp=$f,out=$bf,white=version2.txt tecount.slurm
        sleep 1
    fi
done
fi

if compgen -G "../starsolo/*.v3.Aligned.sortedByCoord.out.bam" >/dev/null; then
for f in  ../starsolo/*.v3.Aligned.sortedByCoord.out.bam
do
    root=`basename $f`
    bf=`echo $root | sed -r 's/.v3.Aligned.sortedByCoord.out.bam//g' | sed -r 's/.gz//g'`
    p1=`echo $root`
    tt=`echo $bf.tsv.gz`
    if [ ! -f $tt ]
    then
        echo PE V3 ... $tt 
        sbatch -J tec.$bf --output=$bf.out --export=ALL,inp=$f,out=$bf,white=version3.txt tecount.slurm
        sleep 1
    fi
done
fi

if compgen -G "../starsolo/*.v4.Aligned.sortedByCoord.out.bam" >/dev/null; then
for f in  ../starsolo/*.v4.Aligned.sortedByCoord.out.bam
do
    root=`basename $f`
    bf=`echo $root | sed -r 's/.v4.Aligned.sortedByCoord.out.bam//g' | sed -r 's/.gz//g'`
    p1=`echo $root`
    tt=`echo $bf.tsv.gz`
    if [ ! -f $tt ]
    then
        echo PE V3 ... $tt 
        sbatch -J tec.$bf --output=$bf.out --export=ALL,inp=$f,out=$bf,white=version4.txt tecount.slurm
        sleep 1
    fi
done
fi

if compgen -G "../starsolo/*.c4.Aligned.sortedByCoord.out.bam" >/dev/null; then
for f in  ../starsolo/*.c4.Aligned.sortedByCoord.out.bam
do
    root=`basename $f`
    bf=`echo $root | sed -r 's/.c4.Aligned.sortedByCoord.out.bam//g' | sed -r 's/.gz//g'`
    p1=`echo $root`
    tt=`echo $bf.tsv.gz`
    if [ ! -f $tt ]
    then
        echo PE C4 ... $tt 
        sbatch -J tec.$bf --output=$bf.out --export=ALL,inp=$f,out=$bf,white=c4_barcodes_doubles.txt tecount.slurm
        sleep 1
    fi
done
fi

