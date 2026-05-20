#!/bin/bash

set -e 
set -u 

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

mkdir -p results

LOG_FILE="run_$(date +%Y%m%d_%H%M%S).log"

print_status() {
    echo -e "${BLUE}[$(date +'%Y-%m-%d %H:%M:%S')]${NC} $1"
}

print_success() {
    echo -e "${GREEN}[$(date +'%Y-%m-%d %H:%M:%S')] ✓ $1${NC}"
}

print_error() {
    echo -e "${RED}[$(date +'%Y-%m-%d %H:%M:%S')] ✗ ERROR: $1${NC}"
}

print_warning() {
    echo -e "${YELLOW}[$(date +'%Y-%m-%d %H:%M:%S')] ⚠ WARNING: $1${NC}"
}

run_script() {
    local script_name=$1
    local script_path="scripts/${script_name}"
    
    if [ ! -f "$script_path" ]; then
        print_error "Script not found: $script_path"
        return 1
    fi
    
    print_status "Running: $script_name"
    
    if python "$script_path" 2>&1 | tee -a "$LOG_FILE"; then
        print_success "Completed: $script_name"
        return 0
    else
        print_error "Failed: $script_name"
        return 1
    fi
}

main() {
    print_status "========================================="
    print_status "Flavivirus Genomic Analysis Pipeline"
    print_status "========================================="
    print_status "Log file: $LOG_FILE"
    echo ""
    
    if [ ! -d "scripts" ]; then
        print_error "scripts/ directory not found"
        exit 1
    fi

    if [ ! -d "data" ]; then
        print_warning "data/ directory not found"
        print_warning "Please ensure input files are available"
    fi

    print_status "Stage 1/5: Loading RefSeq data"
    run_script "data.py" || exit 1
    echo ""
    
    print_status "Stage 2/5: Extracting mature proteins"
    run_script "extraction.py" || exit 1
    echo ""
    
    print_status "Stage 3/5: MCL clustering"
    run_script "clustering.py" || exit 1
    echo ""
    
    print_status "Stage 4/5: ClustalO alignment"
    run_script "alignment.py" || exit 1
    echo ""
    
    print_status "Stage 5/5: Building profiles"
    run_script "profiles.py" || exit 1
    echo ""

    print_status "========================================="
    print_success "Pipeline completed successfully!"
    print_status "========================================="
    print_status "Results saved in: results/"
    print_status "Log saved in: $LOG_FILE"
}

if main; then
    exit 0
else
    print_error "Pipeline failed. Check log file: $LOG_FILE"
    exit 1
fi