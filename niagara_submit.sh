#!/bin/bash
#SBATCH --partition=generalq          # Queue
#SBATCH --job-name=31522_2x_2.00            # Job name
#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=ingxhu.lim@mail.utoronto.ca # Where to send mail 
#SBATCH --ntasks=1                    # Run a single task  
#SBATCH --cpus-per-task=20            # Number of CPU cores per task
#SBATCH --mem-per-cpu=1G              # Job memory request
#SBATCH --output=31522.out
#SBATCH --error=31522.err
#SBATCH --time=10-00:00:00

#run this code using jbroths:~$ sbatch *script_name.sh*

# DIRECTORY TO RUN - $SLURM_SUBMIT_DIR is directory job was submitted from
cd $SLURM_SUBMIT_DIR
# load modules (must match modules used for compilation)
module load gcc/11.2.0 gnuparallel/20221022

# Turn off implicit threading in Python, R
export OMP_NUM_THREADS=1

# EXECUTION COMMAND; ampersand off 40 jobs and wait

# mkdir -p ${RESULTS_DIR}/${SIM_DIR}

parallel --joblog slurm-$SLURM_31522.log --sshdelay 0.1 --wd $PWD "./3151717.o 3151717 {}" ::: {0..300}
