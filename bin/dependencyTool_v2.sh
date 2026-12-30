set -eu
cluster=$(hostname)

function showHelp() {
        #
        # Display commandline help on STDOUT.
        #
	cat <<EOH
======================================================================================================================
Script that will search for a specific tool/toolversion in the dependencies usage files
Usage:
      	$(basename $0) OPTIONS
Options:
        -h   Show this help.
        -d   Which tool has a dependency on this tool (options are tool or tool/version)
        -w   workDir (default is current directory)

======================================================================================================================
EOH
   	trap - EXIT
        exit 0
}

#
# Get commandline arguments.
#
while getopts ":hw:d:" opt
do
  	case $opt in
                h)
                  	showHelp
                        ;;
                d)	dependencyTool="${OPTARG}"
                        echo "Searching for this tool: ${dependencyTool}"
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
if [[ -z "${dependencyTool:-}" ]]
then
    	echo "You should specify a tool, toolversion or tool/toolversion with -d "
        exit 1
fi


USAGE_FILE="${workDir}/${cluster}_usage_dependencyTool.txt"
CACHE_FILE="${workDir}/${cluster}_module_dependencies.cache"

[[ -z "${dependencyTool}" ]] && exit 0

if [[ ! -s "${CACHE_FILE}" ]]; then
    echo "Building Cache (only once)..."

    # Haal unieke modules uit logs als de lijst nog niet bestaat
    if [[ ! -s "${USAGE_FILE}" ]]; then
        zcat "/var/log/lmod/module_usage-2026"*".gz" \
          | grep -oP '(?<=module=)([^ ]+)' \
          | sort -t '/' -k 1,1f -k 2,2rV -u > "${USAGE_FILE}"
    fi

    # Laad elke module parallel (8 tegelijk) en schrijf alle geladen modules op 1 regel weg
    xargs -P 8 -I {} bash -c '
      if module load "{}/" > /dev/null 2>&1; then
        # Zet de output van module -t list (gescheiden door newlines) op 1 regel met spaties
        deps=$(module -t list 2>&1 | tr "\n" " ")
        echo "{} -> ${deps}"
      fi
    ' < "${USAGE_FILE}" > "${CACHE_FILE}"
    
    echo "Cache saved in ${CACHE_FILE}"
fi

awk -v tool="${dependencyTool}" -F ' -> ' '
  $2 ~ tool {
    print tool " is found in loading the following module: " $1
  }
' "${CACHE_FILE}"
