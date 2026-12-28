#!/bin/bash

# List of epsilon values
#epsilon_values=("1e-3" "1e-4" "1e-5" "1e-6")
#dark_photon_mass_values=("1" "0.5" "0.1" "0.05")

#Exclusion plot 1
#epsilon_values=("1e-2" "5e-3" "2.5e-3" "1e-3" "5e-4" "2.5e-4" "1e-4" "5e-5" "2.5e-5" "1e-5" "5e-6" "2.5e-6" "1e-6")
#dark_photon_mass_values=("1" "0.75" "0.5" "0.25" "0.12"  "0.08" "0.04"  "0.02" "0.01" "0.0075" "0.005" "0.002" "0.001" )

#Exclusion plot 2
#epsilon_values=("1.00e-06" "1.47e-06" "2.15e-06" "3.16e-06" "4.64e-06" "6.81e-06" "1.00e-05" "1.47e-05" "2.15e-05" "3.16e-05" "4.64e-05" "6.81e-05" "0.000100" "0.000147" "0.000215" "0.000316" "0.000464" "0.000681" "0.001000" "0.001468" "0.002154" "0.003162" "0.004642" "0.006813" "0.010000" "0.014678" "0.021544" "0.031623" "0.046416" "1.000000")
#dark_photon_mass_values=("3.00e+01" "2.04e+01" "1.39e+01" "9.48e+00" "6.46e+00" "4.40e+00" "3.00e+00" "2.04e+00" "1.39e+00" "0.948244" "0.646168" "0.440127" "0.299897" "0.204336" "0.139223" "0.094824" "0.064617" "0.044013" "0.029990" "0.020434" "0.013922" "0.009482" "0.006462" "0.004401" "0.002999" "0.002043" "0.001392" "9.48e-04" "6.46e-04" "1.00e-02")

#Exclusion plot 3
#epsilon_values=("1.00e-05" "1.27e-05" "1.61e-05" "2.04e-05" "2.59e-05" "3.29e-05" "4.18e-05" "5.30e-05" "6.72e-05" "8.53e-05" "1.08e-04" "1.37e-04" "1.74e-04" "2.21e-04" "2.81e-04" "3.56e-04" "4.52e-04" "5.74e-04" "7.28e-04" "9.24e-04" "1.17e-03" "1.49e-03" "1.89e-03" "2.40e-03" "3.04e-03" "3.86e-03" "4.89e-03" "6.21e-03" "7.88e-03" "1.00e-02")

#dark_photon_mass_values=("3.00e-02" "3.52e-02" "4.12e-02" "4.83e-02" "5.66e-02" "6.64e-02" "7.78e-02" "9.12e-02" "1.07e-01" "1.25e-01" "1.47e-01" "1.72e-01" "2.02e-01" "2.36e-01" "2.77e-01" "3.25e-01" "3.81e-01" "4.46e-01" "5.23e-01" "6.13e-01" "7.19e-01" "8.42e-01" "9.87e-01" "1.16e+00" "1.36e+00" "1.59e+00" "1.86e+00" "2.18e+00" "2.56e+00" "3.00e+00")


#Exclusion plot 8, 9, 10, 12
# epsilon_values_0=("1.00e-05" "1.00e-04" "1.00e-03"  "1.00e-02")
# dark_photon_mass_values_0=("3.00e-02" "3.00e-01" "3.00e+00")

#Exclusion plot 33, 34
# epsilon_values_0=("1.00e-03")
# dark_photon_mass_values_0=("0.00e+00" "2.56e-02" "5.13e-02" "7.69e-02" "1.03e-01" "1.28e-01" "1.54e-01" "1.79e-01" "2.05e-01" "2.31e-01" "2.56e-01" "2.82e-01" "3.08e-01" "3.33e-01" "3.59e-01" "3.85e-01" "4.10e-01" "4.36e-01" "4.62e-01" "4.87e-01" "5.13e-01" "5.38e-01" "5.64e-01" "5.90e-01" "6.15e-01" "6.41e-01" "6.67e-01" "6.92e-01" "7.18e-01" "7.44e-01" "7.69e-01" "7.95e-01" "8.21e-01" "8.46e-01" "8.72e-01" "8.97e-01" "9.23e-01" "9.49e-01" "9.74e-01" "1.00e+00")

#Exclusion plot 11
#epsilon_values_1=("1.00e-03");
#dark_matter_mass_values_1=("1.00e-03" "8.11e-03" "1.52e-02" "2.23e-02" "2.94e-02" "3.66e-02" "4.37e-02" "5.08e-02" "5.79e-02" "6.50e-02" "3.0e-1"); 

#Exclusion Plot 13
#epsilon_values_1=("1.00e-03");

#dark_matter_mass_values_1=("1.38e-02" "2.66e-02" "3.94e-02" "5.22e-02" "6.50e-02" "7.78e-02" "9.06e-02" "1.03e-01" "1.16e-01" "1.29e-01" "1.42e-01" "1.55e-01" "1.67e-01" "1.80e-01" "1.93e-01" "2.06e-01" "2.19e-01" "2.31e-01" "2.44e-01" "2.57e-01" "2.70e-01" "2.82e-01" "2.95e-01" "3.08e-01" "3.21e-01" "3.34e-01" "3.46e-01" "3.59e-01" "3.72e-01" "3.85e-01" "3.98e-01" "4.10e-01" "4.23e-01" "4.36e-01" "4.49e-01" "4.62e-01" "4.74e-01" "4.87e-01" "5.00e-01");
#("1.00e-03" "1.38e-02" "2.66e-02" "3.94e-02" "5.22e-02" "6.50e-02" "7.78e-02" "9.06e-02" "1.03e-01" "1.16e-01" "1.29e-01" "1.42e-01" "1.55e-01" "1.67e-01" "1.80e-01" "1.93e-01" "2.06e-01" "2.19e-01" "2.31e-01" "2.44e-01" "2.57e-01" "2.70e-01" "2.82e-01" "2.95e-01" "3.08e-01" "3.21e-01" "3.34e-01" "3.46e-01" "3.59e-01" "3.72e-01" "3.85e-01" "3.98e-01" "4.10e-01" "4.23e-01" "4.36e-01" "4.49e-01" "4.62e-01" "4.74e-01" "4.87e-01" "5.00e-01");

#Exclusion Plot 14, 15, 16
# epsilon_values_1=("1.00e-06" "1.27e-06" "1.60e-06" "2.03e-06" "2.57e-06" "3.26e-06" "4.12e-06" "5.22e-06" "6.61e-06" "8.38e-06" "1.06e-05" "1.34e-05" "1.70e-05" "2.15e-05" "2.73e-05" "3.46e-05" "4.38e-05" "5.54e-05" "7.02e-05" "8.89e-05" "1.13e-04" "1.43e-04" "1.80e-04" "2.29e-04" "2.89e-04" "3.67e-04" "4.64e-04" "5.88e-04" "7.44e-04" "9.43e-04" "1.19e-03" "1.51e-03" "1.91e-03" "2.42e-03" "3.07e-03" "3.89e-03" "4.92e-03" "6.24e-03" "7.90e-03" "1.00e-02");
# dark_matter_mass_values_1=("1.10e-02" "1.22e-02" "1.34e-02" "1.48e-02" "1.63e-02" "1.80e-02" "1.98e-02" "2.19e-02" "2.41e-02" "2.66e-02" "2.93e-02" "3.23e-02" "3.57e-02" "3.93e-02" "4.34e-02" "4.78e-02" "5.27e-02" "5.81e-02" "6.41e-02" "7.07e-02" "7.80e-02" "8.60e-02" "9.48e-02" "1.05e-01" "1.15e-01" "1.27e-01" "1.40e-01" "1.55e-01" "1.71e-01" "1.88e-01" "2.07e-01" "2.29e-01" "2.52e-01" "2.78e-01" "3.07e-01" "3.38e-01" "3.73e-01" "4.11e-01" "4.53e-01" "5.00e-01");

#Exclusion 18, 19, 20, 21, 22, 23, 24, 25, 26
# epsilon_values_1=("8.89e-05");
# dark_matter_mass_values_1=("1.10e-02" "1.22e-02" "1.34e-02" "1.48e-02" "1.63e-02" "1.80e-02" "1.98e-02" "2.19e-02" "2.41e-02" "2.66e-02" "2.93e-02" "3.23e-02" "3.57e-02" "3.93e-02" "4.34e-02" "4.78e-02" "5.27e-02" "5.81e-02" "6.41e-02" "7.07e-02" "7.80e-02" "8.60e-02" "9.48e-02" "1.05e-01" "1.15e-01" "1.27e-01" "1.40e-01" "1.55e-01" "1.71e-01" "1.88e-01" "2.07e-01" "2.29e-01" "2.52e-01" "2.78e-01" "3.07e-01" "3.38e-01" "3.73e-01" "4.11e-01" "4.53e-01" "5.00e-01");

#Exclusion Plot test 17, 27
# epsilon_values_1=("1.51e-04")
# dark_matter_mass_values_1=("7.5e-02")

# Exclusion Plot 28, 29, 31 (Production Run)
#epsilon_values_1=("5.0e-03"  "5.0e-04" "5.0e-05")
#dark_matter_mass_values_1=("1.0e-02" "5.0e-02" "1.0e-01" "2.5e-01" "4.0e-01")
# dark_matter_mass_values_1=("1.0e-01")

#Exclusion Plot test 35
# epsilon_values_1=("1.0e-03")
# dark_matter_mass_values_1=("1.00e-02" "1.74e-02" "2.49e-02" "3.23e-02" "3.97e-02" "4.72e-02" "5.46e-02" "6.21e-02" "6.95e-02" "7.69e-02" "8.44e-02" "9.18e-02" "9.92e-02" "1.07e-01" "1.14e-01" "1.22e-01" "1.29e-01" "1.36e-01" "1.44e-01" "1.51e-01" "1.59e-01" "1.66e-01" "1.74e-01" "1.81e-01" "1.88e-01" "1.96e-01" "2.03e-01" "2.11e-01" "2.18e-01" "2.26e-01" "2.33e-01" "2.41e-01" "2.48e-01" "2.55e-01" "2.63e-01" "2.70e-01" "2.78e-01" "2.85e-01" "2.93e-01" "3.00e-01")

#Exclusion Plot test 30 
# epsilon_values_1=("5.0e-03")
# dark_matter_mass_values_1=("1.5e-01")

# Exclusion Plot 36: 
# epsilon_values_1=("5.0e-03")
# dark_matter_mass_values_1=("1.0e-03" "2.0e-3" "5.0e-3" "7.0e-3" "2.57e-1")

# Exclusion Plot 37: 
epsilon_values_1=("5.0e-03")
dark_matter_mass_values_1=("1.0e-03" "2.59e-1" "2.52e-1" "2.54e-1" "2.57e-1" "2.59e-1" "2.62e-1")


input_file="SBND_parameterFile.dat"

mode=1 #0 = varying eps, mV; 1 = varying eps, mX
exclusion=37

mX=0.01

if [ "$mode" -eq 0 ]; then

    TEMPLATE_CONFIG="$input_file"
    BDNMC_DIR="/nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys"

    #Save Directories
    EVENT_DIR="${BDNMC_DIR}/Events/Exclusion${exclusion}"
    CONFIG_ARCHIVE_DIR="${EVENT_DIR}/Configs"

    mkdir -p "$CONFIG_ARCHIVE_DIR"
    mkdir -p "$EVENT_DIR"

    for epsilon in "${epsilon_values_0[@]}"; do
        for mass in "${dark_photon_mass_values_0[@]}"; do #For DM Photon mass

            run_name="eps${epsilon}_mV${mass}"
            RUN_CONFIG_NAME="config_${run_name}.dat"
            RUN_CONFIG_PATH="${BDNMC_DIR}/${RUN_CONFIG_NAME}"

            # Copy the template into the running config
            cp "$TEMPLATE_CONFIG" "$RUN_CONFIG_PATH"

            # Replace only the first occurrence of "epsilon"
            if grep -q "epsilon" "$RUN_CONFIG_PATH"; then
                sed -i "0,/epsilon/s/epsilon [^ ]*/epsilon $epsilon/" "$RUN_CONFIG_PATH"
            fi

            # Replace dark_photon_mass and dark_matter_mass
            if grep -q "dark_photon_mass" "$RUN_CONFIG_PATH"; then
                sed -i "0,/dark_photon_mass/s/dark_photon_mass [^ ]*/dark_photon_mass $mass/" "$RUN_CONFIG_PATH"
                sed -i "0,/dark_matter_mass/s/dark_matter_mass [^ ]*/dark_matter_mass $mX/" "$RUN_CONFIG_PATH"
            fi

            # Run simulation
            ./bin/BDNMC $RUN_CONFIG_NAME

            echo "Updated parameter.dat with epsilon $epsilon and dark_photon_mass $mass"

            # Archive the config
            mv "$RUN_CONFIG_PATH" "${CONFIG_ARCHIVE_DIR}/${RUN_CONFIG_NAME}"

            mv ${BDNMC_DIR}/Events/events.dat ${EVENT_DIR}/events_${epsilon}_${mass}.dat
        done
    done

    mv ${BDNMC_DIR}/Events/summary.dat ${EVENT_DIR}/summary.dat
fi



# if [ "$mode" -eq 0 ]; then
#     for epsilon in "${epsilon_values_0[@]}"; do
# 	for mass in "${dark_photon_mass_values_0[@]}"; do #For DM Photon mass
	    
#             # Replace only the first occurrence of "epsilon" if it hasn't been updated yet
#             if grep -q "epsilon" "$input_file"; then
# 		sed -i "0,/epsilon/s/epsilon [^ ]*/epsilon $epsilon/" "$input_file"
#             fi
	    
#             # Replace only the first occurrence of "dark_photon_mass" if it hasn't been updated yet
#             if grep -q "dark_photon_mass" "$input_file"; then
# 		sed -i "0,/dark_photon_mass/s/dark_photon_mass [^ ]*/dark_photon_mass $mass/" "$input_file"
# 		#if grep -q "dark_matter_mass" "$input_file"; then
# 		sed -i "0,/dark_matter_mass/s/dark_matter_mass [^ ]*/dark_matter_mass $mX/" "$input_file"
#             fi
	    
#             # Run simulation with different epsilon and mass values
#             ./bin/BDNMC $input_file
	    
	    	    
#             # Print a message indicating the update
#             echo "Updated parameter.dat with epsilon $epsilon and dark_photon_mass $mass"
	    
# 	    mv /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/events.dat /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/Exclusion${exclusion}/events_${epsilon}_${mass}.dat
# 	done
#     done
    
#     mv /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/summary.dat /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/Exclusion${exclusion}/summary.dat
# fi


#################################################################################################################################################################################


if [ "$mode" -eq 1 ]; then


    TEMPLATE_CONFIG="$input_file"
    BDNMC_DIR="/nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys"

    #Save Directories
    EVENT_DIR="${BDNMC_DIR}/Events/Exclusion${exclusion}"
    CONFIG_ARCHIVE_DIR="${EVENT_DIR}/Configs"

    mkdir -p "$CONFIG_ARCHIVE_DIR"
    mkdir -p "$EVENT_DIR"

    # Loop through each epsilon and mass value
    for epsilon in "${epsilon_values_1[@]}"; do   
	    for mass in "${dark_matter_mass_values_1[@]}"; do #For DM Particle mass

	        mass_decimal=$(echo "$mass" | sed 's/e/*10^/g')
            
            run_name="eps${epsilon}_mX${mass}"
            RUN_CONFIG_NAME="config_${run_name}.dat"
            RUN_CONFIG_PATH="${BDNMC_DIR}/${RUN_CONFIG_NAME}"
            # Copy the template into the running config
            cp "$TEMPLATE_CONFIG" "$RUN_CONFIG_PATH"



            if [ "$(echo "$mass_decimal > 0.0651" | bc -l)" -eq 1 ]; then
               # sed -i '/production_channel pi0_decay/s/^/#/' "$RUN_CONFIG"
                   sed -i '
                        /production_channel pi0_decay/{
                            s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                        }
                    ' "$RUN_CONFIG_PATH"

            fi
            
            if [ "$(echo "$mass_decimal > 0.25" | bc -l)" -eq 1 ]; then
                # sed -i '/production_channel eta_decay/s/^/#/' "$RUN_CONFIG"
                sed -i '
                        /production_channel eta_decay/{
                            s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                        }
                    ' "$RUN_CONFIG_PATH"

            fi
	                if [ "$(echo "$mass_decimal > 0.478" | bc -l)" -eq 1 ]; then
                # sed -i '/production_channel eta_decay/s/^/#/' "$RUN_CONFIG"
                sed -i '
                        /production_channel etap_decay/{
                            s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                            n; s/^/#/
                        }
                    ' "$RUN_CONFIG_PATH"

            fi
	    
            # Replace only the first occurrence of "epsilon" if it hasn't been updated yet
            if grep -q "epsilon" "$RUN_CONFIG_PATH"; then
		        sed -i "0,/epsilon/s/epsilon [^ ]*/epsilon $epsilon/" "$RUN_CONFIG_PATH"
            fi
	    
            # Replace only the first occurrence of "dark_matter_mass" if it hasn't been updated yet
            # Choose mV so that it is 3x larger than mX (commonly seen in papers)
            if grep -q "dark_matter_mass" "$RUN_CONFIG_PATH"; then
                mV=$(echo "scale=6; $mass_decimal * 3.0" | bc)
                sed -i '0,/dark_photon_mass/s/dark_photon_mass [^ ]*/dark_photon_mass '"$mV"'/g' "$RUN_CONFIG_PATH"
                sed -i "0,/dark_matter_mass/s/dark_matter_mass [^ ]*/dark_matter_mass $mass/" "$RUN_CONFIG_PATH"
            fi
	    
            # Run simulation with different epsilon and mass values
            ./bin/BDNMC $RUN_CONFIG_NAME


            # Uncomment lines when done using them...Going to undo this so the configuration of runtime is kept
            # if [ "$(echo "$mass_decimal > 0.0651" | bc -l)" -eq 1 ]; then
            #     sed -i '/production_channel pi0_decay/s/^#//' "$RUN_CONFIG"
            # fi

            # if [ "$(echo "$mass_decimal > 0.25" | bc -l)" -eq 1 ]; then
            #     sed -i '/production_channel eta_decay/s/^#//' "$RUN_CONFIG"
            # fi
            
            
            # Print a message indicating the update
            echo "Updated parameter.dat with epsilon $epsilon and dark_matter_mass $mass"
            mv "$RUN_CONFIG_PATH" "${CONFIG_ARCHIVE_DIR}/${RUN_CONFIG_NAME}"

	        mv /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/events.dat /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/Exclusion${exclusion}/events_${epsilon}_${mass}.dat
	    done
    done
    
    mv /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/summary.dat /nfs/disk1/users/mdubnowski/SBND/BdNMC_Mphys/Events/Exclusion${exclusion}/summary.dat
fi



