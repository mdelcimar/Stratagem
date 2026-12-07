# Stratagem C converter

Conversor multithread em C para transformar arquivos binarios Y do Stratagem em series temporais de alta (`H`) e baixa (`L`) frequencia.

O programa usa a mesma logica do `stratagem.m`: leitura dos blocos Y, tratamento das tendencias, janela Hann, FFT/IFFT, leitura de `SENSORS.TBL`, ganhos/filtros e deconvolucao de cada canal.

## Compilar

```sh
make
```

## Usar

Processar todos os arquivos Y de um diretorio:

```sh
./stratagem-c -in="/caminho/dados" -out="/caminho/saida" -seg=4096 -threads=8
```

Processar arquivos Y especificos:

```sh
./stratagem-c -in="/caminho/dados" -out="/caminho/saida" -threads=8 YPATOS.001 YPATOS.002
```

Opcoes:

- `-in=<diretorio>`: diretorio com Y files e `SENSORS.TBL`.
- `-out=<diretorio>`: diretorio das saidas H/L.
- `-seg=<tamanho>`: tamanho do segmento, minimo 128, padrao 4096.
- `-threads=<numero>`: numero de workers pthread, padrao CPU count.
- `-nohigh`: nao gera arquivos `H...`.
- `-nolow`: nao gera arquivos `L...`.

Os nomes de saida sao `H`/`L` + nome do arquivo Y. Exemplo: `YPATOS.001` gera `LYPATOS.001` e `HYPATOS.001`.

## Escopo

Este programa implementa a conversao de series temporais Y em sinais de alta e baixa frequencia. Ele nao calcula os arquivos X de crosspower nem os arquivos Z de impedancia, que sao etapas posteriores descritas no manual.
