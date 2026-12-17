#! /bin/sh

# Get the OOMPH-LIB root directory from a makefile
OOMPH_ROOT_DIR=$1

#Set the number of tests to be checked
NUM_TESTS=3

# Setup validation directory
#---------------------------
rm -rf Validation
mkdir Validation

#######################################################################

# Validation for disk oscillation
#--------------------------------

cd Validation
mkdir RESLT

echo "Running disk oscillation validation "
../disk_oscillation --validation > OUTPUT 

echo "done"
echo " " >> validation.log
echo "Disk oscillation validation" >> validation.log
echo "---------------------------" >> validation.log
echo " " >> validation.log
echo "Validation directory: " >> validation.log
echo " " >> validation.log
echo "  " `pwd` >> validation.log
echo " " >> validation.log
cat RESLT/displ9.dat RESLT/trace.dat \
    > disk_oscillation_results.dat


if test "$2" = "no_fpdiff"; then
  echo "dummy [OK] -- Can't run fpdiff.py because we don't have python or validata" >> validation.log
else
$OOMPH_ROOT_DIR/scripts/fpdiff.py ../validata/disk_oscillation_results.dat.gz \
    disk_oscillation_results.dat >> validation.log
fi



# Validation for disk oscillation with non-mass-conserving growth
#----------------------------------------------------------------
rm -rf RESLT
mkdir RESLT

echo "Running disk oscillation validation with non-mass-conserving growth "
../disk_oscillation --validation --gamma 1.5 > OUTPUT_growth

echo "done"
echo " " >> validation.log
echo "Disk oscillation validation (non-mass-conserving growth)" >> validation.log
echo "--------------------------------------------------------" >> validation.log
echo " " >> validation.log
echo "Validation directory: " >> validation.log
echo " " >> validation.log
echo "  " `pwd` >> validation.log
echo " " >> validation.log
cat RESLT/displ9.dat RESLT/trace.dat \
    > disk_oscillation_growth_results.dat


if test "$2" = "no_fpdiff"; then
  echo "dummy [OK] -- Can't run fpdiff.py because we don't have python or validata" >> validation.log
else
$OOMPH_ROOT_DIR/scripts/fpdiff.py ../validata/disk_oscillation_growth_results.dat.gz \
    disk_oscillation_growth_results.dat >> validation.log
fi


# Validation for disk oscillation with mass-conserving growth
#------------------------------------------------------------
rm -rf RESLT
mkdir RESLT

echo "Running disk oscillation validation with mass-conserving growth "
../disk_oscillation --validation --gamma 1.5 --mass_conserving_growth \
    > OUTPUT_mass_conserving_growth

echo "done"
echo " " >> validation.log
echo "Disk oscillation validation (mass-conserving growth)" >> validation.log
echo "----------------------------------------------------" >> validation.log
echo " " >> validation.log
echo "Validation directory: " >> validation.log
echo " " >> validation.log
echo "  " `pwd` >> validation.log
echo " " >> validation.log
cat RESLT/displ9.dat RESLT/trace.dat \
    > disk_oscillation_mass_conserving_growth_results.dat


if test "$2" = "no_fpdiff"; then
  echo "dummy [OK] -- Can't run fpdiff.py because we don't have python or validata" >> validation.log
else
$OOMPH_ROOT_DIR/scripts/fpdiff.py \
    ../validata/disk_oscillation_mass_conserving_growth_results.dat.gz \
    disk_oscillation_mass_conserving_growth_results.dat >> validation.log
fi


# Append output to global validation log file
#--------------------------------------------
cat validation.log >> $OOMPH_ROOT_DIR/validation.log


cd ..



#######################################################################


#Check that we get the correct number of OKs
# validate_ok_count will exit with status
# 0 if all tests has passed.
# 1 if some tests failed.
# 2 if there are more 'OK' than expected.
. $OOMPH_ROOT_DIR/scripts/validate_ok_count

# Never get here
exit 10
