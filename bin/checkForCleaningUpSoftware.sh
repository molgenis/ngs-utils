set -eu
cluster=$(hostname)

function showHelp() {
	#
	# Display commandline help on STDOUT.
	#
	cat <<EOH
======================================================================================================================
Script to check which software to clean up
Usage:
	$(basename $0) OPTIONS
Options:
	-h   Show this help.
	-c   only create uniq dependencies file for this cluster
	-s   skip creating dependencies file for this cluster (only run the removal part)
	-w   workDir (default is current directory)

======================================================================================================================
EOH
	trap - EXIT
	exit 0
}


#
# Get commandline arguments.
#
declare group=''
createDependenciesOnly=''
removingOnly=''
while getopts ":cshw:" opt
do
	case $opt in
		h)
			showHelp
			;;
		c)
			createDependenciesOnly='true'
			removingOnly='false'
			echo "only create uniq dependencies file for this cluster"
			;;
		s)
			removingOnly='true'
			createDependenciesOnly='false'
			echo "skip creating dependencies file for this cluster (only run the removal part)"
			;;
		w)
			workDir="${OPTARG}"
			;;
	esac
done

if [[ -z "${workDir:-}" ]]
then
	workDir=$(pwd) 
fi


clusters=()
if [[ "${cluster}" == 'vt-dai' || "${cluster}" == 'nb-dai' ]]
then
	typeOfCluster='research'
	clusters=('vt-dai' 'nb-dai')
#elif 	[[ "${cluster}" == 'wh-dai' || "${cluster}" == 'betabarrel' || "${cluster}" == 'copperfist' ]]
#then
#	typeOfCluster='diagnostics'
#	clusters=('wh-dai' 'betabarrel' 'copperfist')
elif 	[[ "${cluster}" == 'betabarrel' || "${cluster}" == 'copperfist' ]]
then
	typeOfCluster='diagnostics'
	clusters=('betabarrel' 'copperfist')
elif 	[[ "${cluster}" == 'tl-dai' || "${cluster}" == 'hc-dai' || "${cluster}" == 'lt-dai' ]]
then
	typeOfCluster='research_test'
	clusters=('tl-dai' 'hc-dai' 'lt-dai')
fi


if [[ "${createDependenciesOnly}" == 'true' || "${createDependenciesOnly}" == '' ]]
then
	rm -f "${workDir}/${cluster}_usage.txt" "${workDir}/${cluster}_usage_dependencies.txt" "${workDir}/${cluster}_usage_dependencies_uniq.txt"
	
	echo "${typeOfCluster} cluster"

	zcat "/var/log/lmod/module_usage-2026"*".gz" | grep -oP '(?<=module=)([^ ]+)' | sort -t '/' -k 1,1f -k 2,2rV | uniq > "${workDir}/${cluster}_usage.txt"
	while read line
	do 
	# the forward slash after the module load is to prevent it from doing the default (in case of Java/25, to end with forward slash it will do an exact match without autofill"
		if module load "${line}/" 
		then
			module -t list >> "${workDir}/${cluster}_usage_dependencies.txt" 
			module purge
			echo "${line} done" 
		else
			echo "tool ${line} does not exist anymore"
			if [[ -d "/apps/software/${line}" ]]
			then
				echo "inconsequence detected, no module found but software is still there.. Please check ${line}"
				exit 1
			fi	
		fi
	done < "${workDir}/${cluster}_usage.txt"

	sort -V "${workDir}/${cluster}_usage_dependencies.txt" | uniq > "${workDir}/${cluster}_usage_dependencies_uniq.txt"
fi

if [[ "${removingOnly}" == 'true' || "${removingOnly}" == '' ]]
then
	rm -f "${workDir}/${cluster}_usage_dependencies_uniq_merged.txt"


	# merge with THE other cluster and uniqify
	readarray -t uniqFiles < <(find . -maxdepth 1 -mindepth 1 -type f -name "*_usage_dependencies_uniq.txt")
	if [[ "${#uniqFiles[@]}" -eq '0' ]]
	then
		echo "there are no usage_dependencies_uniq.txt detected, cannot proceed"
		exit 1
	elif [[ "${#uniqFiles[@]}" -ne "${#clusters[@]}" ]]
	then
		echo "WARNING: We were expecting ${#clusters[@]} dependencies_uniq.txt files, but only found ${#uniqFiles[@]}"
		echo "When the files from the other cluster(s) is/are copied run this script with -s option to skip creating the dependency file for this cluster: bash checkForCleaningUpSoftware -s"
		echo 
		read -p "Proceed with ${#uniqFiles[@]} file(s)? (y/N): " -n 1 -r
		echo "" 

		if [[ ! "${REPLY}" =~ ^[Yy]$ ]]; then
			echo "Aborted."
			exit 1
		fi
		
	else
		#check if correct files are pairing with eachother
		for cl in ${clusters[@]}
		do
			if [[ ! -f "${workDir}/${cl}_usage_dependencies_uniq.txt" ]]
			then
				echo "ERROR: expected this file to be here: ${workDir}/${cl}_usage_dependencies_uniq.txt"
				exit 1
			else
				echo "${workDir}/${cl}_dependencies_uniq.txt exists"
			fi
		done
	fi
	
	echo "All files necessary are in the right location"
	cat "${uniqFiles[@]}" | sort -V | uniq > "${workDir}/${cluster}_usage_dependencies_uniq_merged.txt"
	
	# before starting, remove old runs of this script	
	rm -f "${workDir}/${cluster}_usage_dependencies_uniq_CanBeRemoved.txt"
	rm -f "${workDir}/movingModules.sh"
	rm -f "${workDir}/movingSoftware.sh"
	# cleaning up by checking which tools are in /apps/software but not being used in the last 6 months
	count=0
	countNotFound=0
	for software in /apps/software/*/*
	do
		[[ -d "${software}" ]] || continue
		tool="${software#/apps/software/}"
		toolname="${tool%%/*}"
		toolversion="${tool#*/}"
		
		if grep -Fxq "${tool}" "${workDir}/${cluster}_usage_dependencies_uniq_merged.txt"
		then	
			count=$((count+1))
		else
			regexp="^NGS_Automated/[0-9]+\.[0-9]+\.[0-9]+-[A-Za-z0-9_]+-[0-9]+\.[0-9]+\.[0-9]+$"
			if [[ "${tool}" == "Lua/"*  || "${tool}" == "easyconfigs"* || "${tool}" == "lmod"* || "${tool}" =~ ${regexp} ]]
			then
				echo "skip tool: ${tool}"
				continue
			fi
			countNotFound=$((countNotFound+1))
			for module in "/apps/modules/"*"/${toolname}/${toolversion}.lua"
			do
				[[ -e "$module" ]] || continue
				category=$(basename $(dirname $(dirname "$module")))
				echo "mkdir -p \"/apps/deprecated/modules/${category}/${toolname}\"" >> "${workDir}/movingModules.sh"
				echo "mv -vf \"/apps/modules/${category}/${toolname}/${toolversion}.lua\" \"/apps/deprecated/modules/${category}/${toolname}/${toolversion}.lua\"" >> "${workDir}/movingModules.sh"
			done
			if [[ -d "/apps/software/${tool}" ]]
			then
				mkdir -p "/apps/deprecated/software/${toolname}" >> "${workDir}/movingSoftware.sh"
				mv -vf "/apps/software/${toolname}/${toolversion}" "/apps/deprecated/software/${toolname}/" >> "${workDir}/movingSoftware.sh"
			fi
		fi
	done
	echo "countNotFound: ${countNotFound}"
	if [[ ${countNotFound} == "0" ]]
	then
		echo "Nothing to cleanup, all tools in the software folder were still used in the last 6 months"
	else
		# executing scripts
		echo "About to execute the following script, correct?"
		cat "${workDir}/movingSoftware.sh"
		
		if [[ -f "${workDir}/movingModules.sh" ]]
		then
			cat "${workDir}/movingModules.sh"
		fi
		read -p "Proceed with moving (y/N): " -n 1 -r
		echo "" 

		if [[ ! "${REPLY}" =~ ^[Yy]$ ]]; then
			echo "Aborted."
			exit 1
		fi
	
		echo "bash ${workDir}/movingSoftware.sh"
		if [[ -f "${workDir}/movingModules.sh" ]]
		then
			echo "bash ${workDir}/movingModules.sh"
		else
			echo "WARN: there were no modules to be moved, can be a mistake or it is a ModuleRC"
		fi
	fi
fi
