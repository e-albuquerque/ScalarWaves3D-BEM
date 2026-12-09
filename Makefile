# ==============================================================================
# Makefile - QUADTHSH (3D Scalar Wave BEM em Fortran Moderno + OpenMP)
#
# Uso com mingw32-make no Windows (PowerShell ou CMD):
#   mingw32-make              -> Compila versao otimizada com OpenMP (-O3 -fopenmp)
#   mingw32-make run          -> Compila (se necessario) e executa o programa
#   mingw32-make run THREADS=4-> Executa definindo 4 threads OpenMP
#   mingw32-make debug        -> Compila com verificacoes de limites e backtrace
#   mingw32-make serial       -> Compila sem OpenMP (execucao sequencial)
#   mingw32-make clean        -> Remove executavel e arquivos .mod / .o
#   mingw32-make help         -> Exibe resumo dos comandos disponiveis
# ==============================================================================

FC      := gfortran
SRC     := quadthsh.f90

# Flags de compilacao e linkedicao:
#   -std=f2008 : Garante conformidade com o padrao Fortran Moderno (Fortran 2008)
#   -O3        : Otimizacao de alto nivel (vetorizacao e inlining de rotinas pure)
#   -fopenmp   : Ativa paralelismo multithread OpenMP
#   -Wall -Wextra : Habilita avisos do compilador para manter o codigo limpo
#   -llapack -lblas : Bibliotecas LAPACK (solver ZGESV) e BLAS
FFLAGS_BASE   := -std=f2008 -Wall -Wextra
FFLAGS_OPT    := $(FFLAGS_BASE) -O3 -fopenmp
FFLAGS_SERIAL := $(FFLAGS_BASE) -O3
FFLAGS_DEBUG  := $(FFLAGS_BASE) -g -O0 -fopenmp -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
LDLIBS        := -llapack -lblas

# Configuracao portavel para Windows (mingw32-make) e Linux/WSL (make)
ifeq ($(OS),Windows_NT)
    SHELL := cmd.exe
    EXE   := quadthsh.exe
    ifneq ($(wildcard C:/msys64/ucrt64/bin/gfortran.exe),)
        export PATH := C:\msys64\ucrt64\bin;$(PATH)
    endif
    ifdef THREADS
        RUN_CMD = set OMP_NUM_THREADS=$(THREADS)&& .\$(EXE) $(ARGS)
    else
        RUN_CMD = .\$(EXE) $(ARGS)
    endif
    CLEAN_CMD = del /Q /F $(EXE) *.o *.mod 2>nul || ver >nul
else
    EXE := quadthsh
    ifdef THREADS
        RUN_CMD = OMP_NUM_THREADS=$(THREADS) ./$(EXE) $(ARGS)
    else
        RUN_CMD = ./$(EXE) $(ARGS)
    endif
    CLEAN_CMD = rm -f $(EXE) *.o *.mod
endif

.PHONY: all debug serial run clean help

# Alvo padrao: compilacao otimizada com OpenMP + LAPACK
all: $(EXE)

$(EXE): $(SRC)
	$(FC) $(FFLAGS_OPT) $(SRC) -o $(EXE) $(LDLIBS)

# Alvo didatico para depuracao (verifica indices de arrays fora dos limites, NaN, etc.)
debug: $(SRC)
	$(FC) $(FFLAGS_DEBUG) $(SRC) -o $(EXE) $(LDLIBS)

# Alvo sequencial (sem OpenMP) para comparacao didatica de desempenho
serial: $(SRC)
	$(FC) $(FFLAGS_SERIAL) $(SRC) -o $(EXE) $(LDLIBS)

# Executa o solver (aceita THREADS=N e ARGS="entrada.dat saida.out disp_trac.dat")
run: $(EXE)
	$(RUN_CMD)

# Limpa binarios e arquivos auxiliares de modulos (.mod) gerados pelo gfortran
clean:
	$(CLEAN_CMD)

help:
	@echo ======================================================================
	@echo  Comandos disponiveis (use mingw32-make no Windows ou make no Linux):
	@echo    mingw32-make               - Compila com otimizacao -O3 e OpenMP
	@echo    mingw32-make debug         - Compila em modo debug (-fcheck=all)
	@echo    mingw32-make serial        - Compila versao sequencial (sem OpenMP)
	@echo    mingw32-make run           - Executa o programa compilado
	@echo    mingw32-make run THREADS=4 - Executa usando 4 threads OpenMP
	@echo    mingw32-make clean         - Remove executavel e arquivos .mod/.o
	@echo ======================================================================
