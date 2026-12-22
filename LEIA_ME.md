# BrainEMG 1.0.0 | Primeiro uso

[Guia do estudo](study-companion/README.md) · [Dados por figura e tabela](study-companion/By_item/INDEX.csv) · [BrainEMG 1.0.0 no Zenodo](https://doi.org/10.5281/zenodo.25402453)

O arquivo original [study-0.9](study-0.9/README.md) reproduz 21 figuras. A Figura 7 desse arquivo corresponde à Figura Suplementar 18. O [complemento científico](study-companion/README.md) acrescenta 17 figuras, dados humanos agregados e um índice para todas as 38 figuras e 22 tabelas suplementares. Ele é distribuído aqui separadamente do depósito original. Execute os [comandos de reprodução](README.md) em uma cópia de trabalho. Os scripts recalculam tabelas a partir dos resultados salvos.

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/osmar235/SIMULATOR_BRAIN_MUSCLE/blob/v1.0.0/notebooks/BrainEMG.ipynb)

1. [Abra o BrainEMG no Colab](https://colab.research.google.com/github/osmar235/SIMULATOR_BRAIN_MUSCLE/blob/v1.0.0/notebooks/BrainEMG.ipynb) em uma sessão nova com CPU. Escolha **Ambiente de execução → Executar tudo**. Deixe **UPLOAD_IN_COLAB** desmarcado. A primeira célula baixa o instalador 1.0.0, confere o SHA-256 e verifica a instalação.
2. Aguarde **BrainEMG 1.0.0 | PASS**. Vá até **Experiment** para explorar a gravação de 24 s. Ajuste os parâmetros, clique em **Run / update** e salve com **Export ZIP**.
3. Se a rede bloquear o GitHub, use o [kit do notebook](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/BrainEMG_Notebook_1.0.0.zip) ou o [instalador .whl](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/brain_emg_research-1.0.0-py3-none-any.whl). Marque **UPLOAD_IN_COLAB** na primeira célula, execute tudo e selecione um arquivo. O ZIP do código-fonte não contém o instalador. Se uma biblioteca em uso mudar, reinicie a sessão e execute tudo novamente.

[Guia e controles](notebooks/LEIA_ME.md) · [v1.0.0](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/tag/v1.0.0) · [v0.4.0rc2](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/tree/v0.4.0rc2)

**Para instalar localmente, comece pelo exemplo 03.** Em uma única execução você vai gerar EEG e EMG de dois músculos agonistas do mesmo lado, ver os sinais e comparar o efeito da retificação. Não é necessário baixar dados humanos.

[English](README.md) · [Protocolos e variáveis](docs/PROTOCOLS.md) · [Verificações](docs/VALIDATION.md)

## 1. Instale no Windows

Extraia o ZIP em um caminho curto e com permissão de escrita. Entre na pasta que contém `pyproject.toml` e `examples`. Na barra de endereço do Explorador de Arquivos digite `powershell` e pressione Enter. Confirme a pasta e o Python.

```powershell
Test-Path .\pyproject.toml
py -3.14 --version
```

Espere `True` e `Python 3.14.x`. Se o primeiro comando mostrar `False`, entre na pasta interna `BrainEMG_1.0.0`. Se o segundo falhar, veja as alternativas no final do guia. O projeto requer Python 3.11 ou mais recente com dependências compatíveis. Testamos 3.14 em Windows x64.

Execute estes comandos uma vez. O ambiente fica dentro da pasta extraída e dispensa ativação. A instalação normalmente precisa de internet para buscar dependências.

```powershell
py -3.14 -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".[plot,wavelet]"
.\.venv\Scripts\python.exe -m brain_emg verify
```

Procure `PASS` e `1.0.0`. Essa verificação confere os arquivos instalados. A próxima etapa gera os sinais.

## 2. Faça a primeira simulação

```powershell
.\.venv\Scripts\python.exe examples\03_first_recording.py
```

A primeira execução pode demorar enquanto o Numba compila as funções. O programa mostra onde salvou a pasta `first_recording`. Abra `preview.png`. A figura mostra um segundo de cada sinal, com escalas verticais independentes.

![Sinais simulados com a semente 65](docs/preview.png)

M1 e PMRF são referências internas do simulador. Na coleta de superfície, os sinais observáveis correspondem às três linhas de baixo. A e B são músculos diferentes, cada um com ruído motor próprio.

A tabela usa os segundos 5 a 23 de uma gravação de 24 s. Os números são médias da coerência de Fourier nos bins de 13 a 29 Hz. Com a semente 65, espere aproximadamente estes valores.

| Par | Interferência | EMG retificado |
|---|---:|---:|
| EEG com EMG A | 0,138122 | 0,055142 |
| EMG B com EMG A | 0,280521 | 0,050773 |

O EEG mantém o sinal original nas duas colunas. Na segunda linha, a retificação é aplicada a cada EMG separadamente. Neste exemplo a coerência diminuiu com a retificação nos dois pares. Uma realização isolada não determina qual método detecta melhor uma mudança.

## 3. Mude uma coisa de cada vez

**Mantenha os mesmos sinais e troque a banda.** O exemplo 09 relê `signals.npz` sem gerar outra simulação. O CSV opcional contém os 12.000 instantes da gravação inteira, tempo em segundos e cinco sinais a 500 Hz, sem aplicar o filtro da banda escolhida. A banda vale para a tabela de coerência.

```powershell
.\.venv\Scripts\python.exe examples\09_reuse.py --band alpha --csv first_recording\channels.csv
.\.venv\Scripts\python.exe examples\09_reuse.py --band beta
```

Compare a segunda tabela com `first_recording\beta.json`. O arquivo NPZ continua contendo todos os sinais originais e os metadados. Para abrir o CSV no Excel, importe como texto com separador vírgula e ponto decimal. Para repetir a exportação, escolha outro nome.

**Mantenha a análise e troque a realização.** Rode o exemplo 03 com outra semente. A figura e a tabela passam a refletir a nova realização. A semente muda as fontes e o ruído. Para isolar apenas um componente, consulte os controles em [Protocolos](docs/PROTOCOLS.md).

```powershell
.\.venv\Scripts\python.exe examples\03_first_recording.py --seed 66 --output outputs\seed66
.\.venv\Scripts\python.exe examples\09_reuse.py outputs\seed66\signals.npz --band beta
```

Sem `--output`, novas execuções criam `first_recording_02`, `first_recording_03` e assim por diante. O exemplo 09 sem caminho sempre lê a primeira pasta.

## 4. Escolha a pergunta

| Pergunta | Exemplo |
|---|---|
| Quais perfis estão instalados? | [01](examples/01_inspect_release.py) |
| Como gerar um músculo sem EEG com a c216 nativa? | [02](examples/02_generate_explicitly.py) |
| Como comparar EEG–EMG e EMG–EMG? | [03](examples/03_first_recording.py) |
| Como uma redução de 5% em beta aparece na coerência? | [04](examples/04_attenuation.py) |
| O que acontece quando agrupo cinco tentativas? | [05](examples/05_task.py) |
| Como mover eletrodos mantendo os disparos? | [06](examples/06_surface.py) |
| Como testar tons de 10, 20 e 40 Hz? | [07](examples/07_tones.py) |
| Como obter Fourier, Morlet, área calibrada e envelopes? | [08](examples/08_wavelets.py) |
| Como analisar outra banda e exportar os canais? | [09](examples/09_reuse.py) |

Execute os demais exemplos substituindo o nome do arquivo no comando da etapa 2. Os exemplos 04, 05, 07 e 08 processam gravações mais longas ou múltiplas. O 02 usa `native_c216`. O 03 usa `benchmark_c216`, com entrada tônica diferente. A comparação direta entre esses exemplos não isola a retificação.

## Se algo der errado

- **Python errado ou `py` indisponível.** Confira `python --version` e `where.exe python`. Se `python` abrir uma versão compatível, use `python -m venv .venv`. Se apontar para outro programa, como o PsychoPy, escolha uma instalação independente com `& "C:\caminho\python.exe" -m venv .venv`, substituindo o caminho. Use uma pasta nova para evitar misturar instalações.
- **`No module named brain_emg`.** Reabra a pasta que contém `.venv` e use o executável completo dos comandos acima. O wheel instala a biblioteca. Para acessar `examples`, extraia o ZIP.
- **Faltou a figura.** Instale `".[plot]"` com o mesmo Python e repita o exemplo 03. Os arquivos anteriores são preservados.
- **O arquivo do exemplo 02 não abre em `analyze`.** Esse arquivo contém um músculo. Use `first_recording\signals.npz` do exemplo 03.
- **Não apareceu a área calibrada.** O exemplo curto não possui calibração. Rode o 08, que gera 120 s e analisa 108 s. O comando `analyze` precisa de um segundo livre de cada lado da janela.
- **O resultado diz `inconclusive`.** A mudança não ultrapassou o limiar de decisão. O programa terminou normalmente.

O software acompanha o manuscrito v0.7. As amplitudes são sintéticas. Força e conversão para %MVC continuam experimentais. A distribuição não inclui registros humanos nem o programa externo MyoGen.
