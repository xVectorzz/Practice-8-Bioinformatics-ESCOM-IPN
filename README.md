# Práctica 8: Ramachandran y Mapa de Contactos

Analiza una estructura PDB para generar el diagrama de ángulos diedros (Ramachandran) y el mapa de contactos basado en distancias de carbonos alfa.

## Instrucciones de uso

Asegúrate de tener `Practica8.py` y `model_02.pdb` en tu carpeta. Abre tu terminal y corre estos comandos en orden para preparar el entorno, instalar lo necesario y ejecutar el script:

**En Ubuntu (WSL / Linux):**
```bash
# Crear entorno, activar, instalar dependencias y ejecutar
python3 -m venv bioenv
source bioenv/bin/activate
pip install numpy matplotlib biopython
python3 Practica8.py
```

**En Windows (CMD):**
```cmd
# Crear entorno, activar, instalar dependencias y ejecutar
python -m venv bioenv
bioenv\Scripts\activate
pip install numpy matplotlib biopython
python Practica8.py
```
