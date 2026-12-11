# Release MIT rc2 alinhada ao draft v0.4

A revisão 0.4.0rc2 aplica a confirmação explícita do autor: MIT para os novos componentes V4 e derivados sintéticos, mantendo os avisos existentes. LICENSE, metadados, CITATION.cff e documentação registram o mesmo escopo. A candidata rc1 permanece preservada. Nenhuma publicação externa foi realizada.

A instalação é verificada em ambiente novo, sem system-site-packages, usando os wheels de dependências já obtidos na etapa anterior. São oito testes de engenharia para cada artefato final: configuração congelada, encaminhamento com mock, integridade, leitura/exportação dos resultados arquivados, rejeição de entradas inválidas, importação dos componentes e licença/avisos instalados. O teste com mock não executa o modelo. Os resultados observados da instalação ficam em docs/INSTALLATION_REPORT.json e no recibo externo da rc2.

O código científico, os parâmetros baseline/c216, o banco de kernels e os derivados numéricos são byte a byte idênticos à rc1. Somente versão, verificação de licenças, documentação e empacotamento foram atualizados. Não foram executadas simulações, equações de observador, coerência/CWT, Monte Carlo, testes estatísticos, bootstrap ou registros humanos. Os replays fornecidos continuam sem reexecução nesta tarefa.

O manuscrito v0.4 foi copiado sem alteração como snapshot editorial. Sua redação histórica sobre fechamento de licenças não substitui a declaração atual em LICENSE_STATUS.md. Força/MVC permanece experimental. Dependências e comparadores mantêm suas próprias licenças; o texto do manuscrito não recebe uma nova licença por esta declaração de código e dados sintéticos.

Depois desta verificação, o próximo passo poderá ser escolher o destino público e publicar/taguear os artefatos aprovados. Nenhum GitHub, PyPI ou Zenodo foi alterado nesta preparação local. A orquestração integral da campanha continua distinta da instalação e dos dois replays compactos fornecidos.
