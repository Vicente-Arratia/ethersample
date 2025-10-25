#!/bin/bash
# Pipeline to update ETHER with data from astroqueries to the SDSS, SIMBAD and NED databases.
# Run this script using: path/./pipeline.sh &> path/logs/pipeline.log & (where path is the absolute path to where the file is stored. This way it will run in the background and save the output to a log file)

SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd ) # Get absolute path to this file

# Run astroqueries
python3 "$SCRIPT_DIR/ether_sdss_query.py" &> "$SCRIPT_DIR/logs/ether_sdss_query.log" & # Run the python script in the background and save the output to a log file. This avoids the process getting killed after a disconnect.
sdssid=$! # ID of last executed process
echo -e "\nSDSS astroquery initialized (PID = $sdssid)"

python3 "$SCRIPT_DIR/ether_simbad_query.py" &> "$SCRIPT_DIR/logs/ether_simbad_query.log" &
simbadid=$!
echo -e "\nSIMBAD astroquery initialized (PID = $simbadid)"

python3 "$SCRIPT_DIR/ether_ned_query.py" &> "$SCRIPT_DIR/logs/ether_ned_query.log" &
nedid=$!
echo -e "\nNED astroquery initialized (PID = $nedid)"

# Wait for processes to finish
wait $sdssid
wait $simbadid
wait $neddid

# Update ETHER
python3 "$SCRIPT_DIR/update_ether.py" &> "$SCRIPT_DIR/logs/update_ether.log" &
updateid=$!
echo -e "\nUpdating ETHER... (PID = $updateid)"

wait $updateid
echo -e "\nETHER updated successfully!\n"