#!/bin/bash
DESCRIPTION="""Initialize the current working directory as a run directory (minimal file set). 

usage: 
   init_rd.sh FILE...
      FILE...: Files defining variables used to initialize run directory. The
               rightmost file has the highest precedence.
               
               Each FILE is sourced and the loaded variables are used to
               fill the run directory templates using envsubst.

   init_rd.sh --rundir-vars
      Lists all the RUNDIR variables found in the templates.

   init_rd.sh [-h] [--help]
      Prints this help message.
"""
if [[ ( $* == --help ) ||  ( $* == -h ) || $# -eq 0 ]]; then 
   echo "$DESCRIPTION"
   exit 0
fi 

set -e

THIS_SCRIPTS_DIRECTORY=$(realpath $(dirname "$0"))

if [[ ( $* == --rundir-vars ) ]]; then 
   grep -roh 'RUNDIR_[A-Z_][A-Z_]*' $THIS_SCRIPTS_DIRECTORY | grep -v 'RUNDIR_VARS' |  sort | uniq
   exit 0
fi 

function get_rundir_vars_list() {
   sed -n 's#^\s*\([A-Za-z0-9_][A-Za-z0-9_]*\)=.*#\1#p'
}

# Source given files, and build variable list
variables=
for envfile in "$@"; do
   source $envfile
   variables+="$(cat $envfile | get_rundir_vars_list) "
   export $variables
done
# Source a second time to resolve dependent variables
for envfile in "$@"; do
   source $envfile
   export $variables
done
variables=$(echo $variables | sort | uniq)
envsubst_list="$(printf '${%s} ' $variables)"

COPY_LIST="""
HEMCO_Diagn.rc.templates/HEMCO_Diagn.rc.${RUNDIR_SIM_NAME}
"""

SUBST_LIST="""
geoschem_config.yml.templates/geoschem_config.yml.${RUNDIR_SIM_NAME}
HEMCO_Config.rc.templates/HEMCO_Config.rc.${RUNDIR_SIM_NAME}
HISTORY.rc.templates/HISTORY.rc.${RUNDIR_SIM_NAME}
HEMCO_Config.rc.templates/${RUNDIR_MET_FIELD_CONFIG}
"""

function filename_with_suffixes_removed() {
   basename $(basename $1 .${RUNDIR_SIM_NAME}) .template
}

# Copy files in COPY_LIST to cwd
for fpath in $COPY_LIST; do
   cp $THIS_SCRIPTS_DIRECTORY/$fpath $(filename_with_suffixes_removed $fpath)
done

# Make OutputDir
mkdir -p OutputDir

# Fill both 14CO species lists from the optional species database fragment.
if [[ ${RUNDIR_SIM_NAME} == 14CO ]]; then
   source_database="$THIS_SCRIPTS_DIRECTORY/geoschem_config.yml.templates/species_database_14co_sources.yml"
   source_species=$(awk -F: '/^14CO/ { print $1 }' "$source_database")
   export RUNDIR_14CO_SOURCE_SPECIES=
   envsubst_list+=' ${RUNDIR_14CO_SOURCE_SPECIES}'

   # Refresh only the source entries when reinitializing a run directory.
   awk -v species="${source_species//$'\n'/ }" '
      BEGIN {
         count = split(species, names)
         for (i = 1; i <= count; i++) tagged[names[i] ":"] = 1
      }
      /^[^[:space:]]/ { skip = ($1 in tagged) }
      !skip { print }
   ' species_database.yml > species_database.yml.tmp
   if [[ ${RUNDIR_ISOTOPE_SOURCE_TRACERS:-false} == true ]]; then
      cat "$source_database" >> species_database.yml.tmp
      while read -r species; do
         RUNDIR_14CO_SOURCE_SPECIES+=$'\n'"      - $species"
      done <<< "$source_species"
   fi
   mv species_database.yml.tmp species_database.yml

   # Keep exact daily meteorology within the archive and repeat its first
   # available year for earlier simulations.
   met_first_year=
   met_flag=EFY
   case "${RUNDIR_MET_FIELD_CONFIG}" in
      *_0125) met_first_year=2021 ;;
      *)
         case "${RUNDIR_MET}" in
            MERRA2) met_first_year=1980 ;;
            GEOSIT) met_first_year=1998 ;;
            GEOSFP)
               case "${RUNDIR_GRID_DIR}" in
                  4x5|2x2.5) met_first_year=2013 ;;
                  0.25x0.3125) met_first_year=2014 ;;
               esac
               ;;
            ModelE2.1)
               if [[ ${RUNDIR_MET_AVAIL:-} =~ [0-9]{4} ]]; then
                  met_first_year=${BASH_REMATCH[0]}
                  met_flag=RFY
               fi
               ;;
         esac
         ;;
   esac
fi

# Copy and make substitutions for each file in SUBST_LIST.
for fpath in $SUBST_LIST; do
   output=$(filename_with_suffixes_removed "$fpath")
   if [[ ${RUNDIR_SIM_NAME} == 14CO && ${fpath##*/} == "$RUNDIR_MET_FIELD_CONFIG" && -n $met_first_year ]]; then
      envsubst "$envsubst_list" < "$THIS_SCRIPTS_DIRECTORY/$fpath" |
         awk -v year="$met_first_year" -v flag="$met_flag" '
            NF == 12 && $1 == "*" && $3 ~ /^\$(METDIR|HIGHRES)\// &&
            ($6 == flag || $6 == flag "L") {
               if (match($0, /[[:space:]][0-9][0-9][0-9][0-9]-[0-9][0-9][0-9][0-9]\/[^[:space:]]+[[:space:]]+[ER]FYL?([[:space:]]|$)/)) {
                  date_start = RSTART + 1
                  $0 = substr($0, 1, date_start - 1) year substr($0, date_start + 4)
                  if ($6 == flag && match(substr($0, date_start), "[[:space:]]" flag "[[:space:]]")) {
                     flag_end = date_start + RSTART + length(flag)
                     $0 = substr($0, 1, flag_end - 1) "L" substr($0, flag_end)
                  }
               }
            }
            { print }
         ' > "$output"
   else
      envsubst "$envsubst_list" < "$THIS_SCRIPTS_DIRECTORY/$fpath" > "$output"
   fi
done

# Make links
unlink runScriptSamples
ln -s $THIS_SCRIPTS_DIRECTORY/runScriptSamples runScriptSamples
