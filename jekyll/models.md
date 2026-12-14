---
title: Models
permalink: models/
---

# Models

A transcriptomic model was trained for each RNA phenotype in each tissue. The table below includes models with cis-heritability P-value &lt; 0.01, which were used for TWAS association testing. Thus, for single phenotype modalities such as expression level, there are 0 or 1 models per gene per tissue, while for multi-phenotype modalities such as isoform ratio, there may be multiple models per gene per tissue.

<div class="table-responsive">
  <table class="table table-hover">
    <thead>
      <tr>
        <th title="Tissue used to train the RNA model">Tissue</th>
        <th title="Type of RNA variation modeled, such as expression or splicing">Modality</th>
        <th title="Number of samples in the training panel">Sample size</th>
        <th title="Number of RNA models meeting the cis-heritability cutoff in this panel">Models</th>
      </tr>
    </thead>
    <tbody>
      {% for model in site.data.panels %}
      <tr>
        <td>{{ model.TISSUE }}</td>
        <td>{{ model.MODALITY }}</td>
        <td>{{ model.N }}</td>
        <td>{{ model.N_MODELS }}</td>
      </tr>
      {% endfor %}
    </tbody>
  </table>
</div>
