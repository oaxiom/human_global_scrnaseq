
if compgen -G "../fqs.v1/*.bc.fq.gz" >/dev/null; then
for bc in  ../fqs.v1/*.bc.fq.gz
do
    root=`basename $bc`
    path=`dirname $bc`
    
    bf=`echo $root | sed -r 's#.bc.fq.gz#.v1#g'`
    re=`echo $bc | sed 's#.bc.fq.gz#.read.fq.gz#g'`
    tt=`echo ss.$bf.Aligned.sortedByCoord.out.bam` # outfile
    if [ ! -f $tt ] # Check not already done
    then
        echo STARsolo v1 $tt
        sbatch --output=$bf.out -J solo.$bf --export=ALL,bc=$bc,re=$re,out=$bf.,ver=version1.txt starsolo.slurm
        sleep 2
    fi
done
fi

if compgen -G "../fqs.v2/*.bc.fq.gz" >/dev/null; then
for bc in  ../fqs.v2/*.bc.fq.gz
do
    root=`basename $bc`
    path=`dirname $bc`

    bf=`echo $root | sed -r 's#.bc.fq.gz#.v2#g'`
    re=`echo $bc | sed 's#.bc.fq.gz#.read.fq.gz#g'`
    tt=`echo ss.$bf.Aligned.sortedByCoord.out.bam` # outfile
    if [ ! -f $tt ] # Check not already done
    then
        echo STARsolo v2 $tt
        sbatch --output=$bf.out -J solo.$bf --export=ALL,bc=$bc,re=$re,out=$bf.,ver=version2.txt starsolo.slurm
        sleep 2
    fi
done
fi

if compgen -G "../fqs.v3/*.bc.fq.gz" >/dev/null; then
for bc in  ../fqs.v3/*.bc.fq.gz
do
    root=`basename $bc`
    path=`dirname $bc`

    bf=`echo $root | sed -r 's#.bc.fq.gz#.v3#g'`
    re=`echo $bc | sed 's#.bc.fq.gz#.read.fq.gz#g'`
    tt=`echo ss.$bf.Aligned.sortedByCoord.out.bam` # outfile
    if [ ! -f $tt ] # Check not already done
    then
        echo STARsolo v3 $tt
        sbatch --output=$bf.out -J solo.$bf --export=ALL,bc=$bc,re=$re,out=$bf.,ver=version3.txt starsolo.slurm
        sleep 2
    fi
done
fi

if compgen -G "../fqs.v4/*.bc.fq.gz" >/dev/null; then
for bc in  ../fqs.v4/*.bc.fq.gz
do
    root=`basename $bc`
    path=`dirname $bc`

    bf=`echo $root | sed -r 's#.bc.fq.gz#.v4#g'`
    re=`echo $bc | sed 's#.bc.fq.gz#.read.fq.gz#g'`
    tt=`echo ss.$bf.Aligned.sortedByCoord.out.bam` # outfile
    if [ ! -f $tt ] # Check not already done
    then
        echo STARsolo v4 $tt
        sbatch --output=$bf.out -J solo.$bf --export=ALL,bc=$bc,re=$re,out=$bf.,ver=version4.txt starsolo.slurm
        sleep 2
    fi
done
fi

if compgen -G "../fqs.c4/*.bc.fq.gz" >/dev/null; then
for bc in  ../fqs.c4/*.bc.fq.gz
do
    root=`basename $bc`
    path=`dirname $bc`

    bf=`echo $root | sed -r 's#.bc.fq.gz#.c4#g'`
    re=`echo $bc | sed 's#.bc.fq.gz#.read.fq.gz#g'`
    tt=`echo ss.$bf.Aligned.sortedByCoord.out.bam` # outfile
    if [ ! -f $tt ] # Check not already done
    then
        echo STARsolo C4 $tt
        sbatch --output=$bf.out -J solo.$bf --export=ALL,bc=$bc,re=$re,out=$bf.,ver=c4_barcodes_doubles.txt starsolo.slurm
        sleep 2
    fi
done
fi

if compgen -G "../fqs.gex/*.bc.fq.gz" >/dev/null; then
for bc in  ../fqs.c4/*.bc.fq.gz
do
    root=`basename $bc`
    path=`dirname $bc`

    bf=`echo $root | sed -r 's#.bc.fq.gz#.gex#g'`
    re=`echo $bc | sed 's#.bc.fq.gz#.read.fq.gz#g'`
    tt=`echo ss.$bf.Aligned.sortedByCoord.out.bam` # outfile
    if [ ! -f $tt ] # Check not already done
    then
        echo STARsolo GEXSCOPE $tt
        sbatch --output=$bf.out -J solo.$bf --export=ALL,bc=$bc,re=$re,out=$bf.,ver=gex starsolo.slurm
        sleep 2
    fi
done
fi
