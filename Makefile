#################################################################################
# GLOBALS                                                                       #
#################################################################################

PROJECT_NAME = qtl_workflow
PYTHON_VERSION = 3.11
PYTHON_INTERPRETER = python

#################################################################################
# COMMANDS                                                                      #
#################################################################################


## Install the pixi environments (default + r) and restore renv R packages
.PHONY: requirements
requirements:
	pixi install
	pixi install -e r
	pixi run -e r r-restore




## Delete all compiled Python files
.PHONY: clean
clean:
	find . -type f -name "*.py[co]" -delete
	find . -type d -name "__pycache__" -delete


## Lint using ruff (use `make format` to do formatting)
.PHONY: lint
lint:
	pixi run lint

## Format source code with ruff
.PHONY: format
format:
	pixi run ruff check --fix
	pixi run ruff format



## Restore R packages from renv.lock
.PHONY: r-restore
r-restore:
	pixi run -e r r-restore

## Check R renv status
.PHONY: r-status
r-status:
	pixi run -e r r-status

## Run tests
.PHONY: test
test:
	pixi run test

## Dry-run the eQTL Snakemake DAG on miniature FASTQ
.PHONY: workflow-dryrun
workflow-dryrun:
	pixi run python workflow/eQTL-workflow/test/make_tiny_data.py -o /tmp/eqtl_tiny
	pixi run snakemake -s workflow/eQTL-workflow/Snakefile --configfile /tmp/eqtl_tiny/config.yaml --directory /tmp/eqtl_tiny -n


## Set up Python interpreter environment
.PHONY: create_environment
create_environment:
	
	@echo ">>> Pixi environment will be created when running 'make requirements'"
	
	@echo ">>> Activate with:\npixi shell"
	



#################################################################################
# PROJECT RULES                                                                 #
#################################################################################


## Make dataset
.PHONY: data
data: requirements
	$(PYTHON_INTERPRETER) qtl_workflow/dataset.py


#################################################################################
# Self Documenting Commands                                                     #
#################################################################################

.DEFAULT_GOAL := help

define PRINT_HELP_PYSCRIPT
import re, sys; \
lines = '\n'.join([line for line in sys.stdin]); \
matches = re.findall(r'\n## (.*)\n[\s\S]+?\n([a-zA-Z_-]+):', lines); \
print('Available rules:\n'); \
print('\n'.join(['{:25}{}'.format(*reversed(match)) for match in matches]))
endef
export PRINT_HELP_PYSCRIPT

help:
	@$(PYTHON_INTERPRETER) -c "${PRINT_HELP_PYSCRIPT}" < $(MAKEFILE_LIST)
