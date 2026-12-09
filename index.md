---
layout: single
author_profile: false
permalink: /
---

<section class="hero">
  <img class="hero__photo" src="/images/headshot.jpg" alt="Ethan Rogers">
  <div class="hero__body">
    <p class="hero__eyebrow">PhD student · <a href="https://olga-vitek-lab.khoury.northeastern.edu/" target="_blank">Vitek Lab</a> · <a href="https://www.northeastern.edu/" target="_blank">Northeastern University</a></p>
    <h1 class="hero__title">Howdy, I'm Ethan.</h1>
    <p class="hero__text">PhD student studying statistics for mass spectrometry imaging and spatial omics. I contribute to <a href="https://cardinalmsi.org" target="_blank">Cardinal</a> and help organize <a href="https://computationalproteomics.khoury.northeastern.edu" target="_blank">May Institute</a>.</p>
    <ul class="hero__icons">
      <li><a href="https://scholar.google.com/citations?user=m9n5fjUAAAAJ" target="_blank" aria-label="Google Scholar" title="Google Scholar"><i class="ai ai-google-scholar" aria-hidden="true"></i></a></li>
      <li><a href="https://github.com/EBRogers" target="_blank" aria-label="GitHub" title="GitHub"><i class="fab fa-github" aria-hidden="true"></i></a></li>
      <li><a href="https://orcid.org/0000-0003-3029-2983" target="_blank" aria-label="ORCID" title="ORCID"><i class="ai ai-orcid" aria-hidden="true"></i></a></li>
      <li><a href="https://www.linkedin.com/in/ethanbrogers" target="_blank" aria-label="LinkedIn" title="LinkedIn"><i class="fab fa-linkedin" aria-hidden="true"></i></a></li>
    </ul>
  </div>
</section>

<section class="home-section">
  <h2 class="home-section__title">What I'm up to</h2>

  {% assign graphical_abstract = site.static_files | where: "path", "/images/research/graphical-abstract.webp" | first %}
  <article class="project-card{% if graphical_abstract %} project-card--media project-card--media-right{% endif %}">
    {% if graphical_abstract %}<img class="project-card__image" src="/images/research/graphical-abstract.webp" alt="Graphical abstract: a cycle of five steps for MSI experiments: data preprocessing, filtering and aggregation, statistical modeling, statistical inference shown as a volcano plot, and planning future experiments, which leads back to collecting data." loading="lazy">{% endif %}
    <div class="project-card__body">
      <p class="project-card__tag">Just published</p>
      <h3 class="project-card__title">Workflows for differential analysis of MSI</h3>
      <p class="project-card__text">I developed workflows for differential analysis of multi-sample MSI experiments with complex designs. I showcased this work at ASMS 73 and IMSIS3, and it's now published in <i>Analytical Chemistry</i>! Check out the vignettes to try the workflow yourself.</p>
      <div class="project-card__links">
        <a class="pill pill--primary" href="https://doi.org/10.1021/acs.analchem.6c02397" target="_blank">Paper</a>
        <a class="pill" href="https://ebrogers.github.io/MSI-Arthritis-Vignettes" target="_blank">Vignettes</a>
      </div>
    </div>
  </article>

  <article class="project-card project-card--media">
    <img class="project-card__image" src="/images/research/spatial-effect.webp" alt="3D surface plot of a smooth spatial effect across x and y coordinates, colored from blue (negative) through green and yellow to pink (positive), with its contour map underneath." loading="lazy">
    <div class="project-card__body">
      <p class="project-card__tag">Current project</p>
      <h3 class="project-card__title">Spatial statistics with MSI data</h3>
      <p class="project-card__text">I'm exploring spatial models and MSI data, with the purpose of developing ways to rigorously test how spatial patterns change across conditions and interventions. I presented this work as an oral at ASMS 2026 and as a poster at the Spatial Omics Summer School in Bruges. Stay tuned!</p>
    </div>
  </article>

  <article class="project-card">
    <div class="project-card__body">
      <p class="project-card__tag">Organizing</p>
      <h3 class="project-card__title">May Institute 2027</h3>
      <p class="project-card__text">I help organize May Institute, a series of short courses on statistics, mass spectrometry, and computational biology. May Institute 2027 is coming up May 3-14, 2027, and I'm a lead instructor for the course on open-source workflows for spatial mass spectrometry with Cardinal (May 10-12). Applications open soon!</p>
      <div class="project-card__links">
        <a class="pill pill--primary" href="https://computationalproteomics.khoury.northeastern.edu" target="_blank">May Institute 2027</a>
        <a class="pill" href="https://lp.constantcontactpages.com/sl/nhAT6uG/MIsubscribe" target="_blank">Sign up for updates</a>
      </div>
    </div>
  </article>
</section>

<section class="home-section">
  <h2 class="home-section__title">Updates</h2>

  <ol class="timeline">
    <li class="timeline__item">
      <time class="timeline__date">11/2026</time>
      <p class="timeline__text">My paper on statistical workflows for differential analysis of MSI experiments with complex designs is out in <a href="https://doi.org/10.1021/acs.analchem.6c02397" target="_blank"><i>Analytical Chemistry</i></a>!</p>
    </li>
    <li class="timeline__item">
      <time class="timeline__date">11/2026</time>
      <p class="timeline__text">Taught Cardinal Day 2 (case studies on statistics and machine learning with MSI data) at <a href="https://vitek-lab.github.io/MIe-2026/" target="_blank">May Institute Essentials 2026</a>, a condensed, fully virtual May Institute.</p>
    </li>
    <li class="timeline__item">
      <time class="timeline__date">6/2026</time>
      <p class="timeline__text">Co-taught hands-on analysis of spatial metabolomics data with <a href="https://cardinalmsi.org" target="_blank">Cardinal for MSI</a> and presented a poster at the <a href="https://www.vibconferences.be/events/spatial-omics-summer-school" target="_blank">Spatial Omics Summer School in Bruges, Belgium</a>.</p>
    </li>
    <li class="timeline__item">
      <time class="timeline__date">6/2026</time>
      <p class="timeline__text">Gave an oral at <a href="https://www.asms.org" target="_blank">ASMS 2026</a> in San Diego, CA, on statistical analysis of spatial patterns in multi-tissue MSI experiments.</p>
    </li>
    <li class="timeline__item">
      <time class="timeline__date">5/2026</time>
      <p class="timeline__text">Lectured on statistical analysis of differential abundance at <a href="https://computationalproteomics2026.khoury.northeastern.edu" target="_blank">May Institute 2026</a>.</p>
    </li>
  </ol>

  <details class="timeline-more">
    <summary>Show older updates</summary>
    <ol class="timeline">
      <li class="timeline__item">
        <time class="timeline__date">10/2025</time>
        <p class="timeline__text"><a href="https://bioconductor.org/developers/release-schedule/" target="_blank">Bioconductor 3.22</a> is out, and <a href="https://cardinalmsi.org" target="_blank">Cardinal</a> now supports <a href="/posts/contrasts">custom contrasts for means testing</a>.</p>
      </li>
      <li class="timeline__item">
        <time class="timeline__date">10/2025</time>
        <p class="timeline__text">Attended <a href="https://imsis3.msimaging.science" target="_blank">IMSIS3</a> at the beautiful campus of UC Davis. <a href="/files/posters/IMSIS3_2025_EthanRogers.pdf" target="_blank">Check out my poster.</a></p>
      </li>
      <li class="timeline__item">
        <time class="timeline__date">6/2025</time>
        <p class="timeline__text">Attended <a href="https://www.asms.org" target="_blank">ASMS 73</a> in Baltimore, MD. My first ASMS!</p>
      </li>
      <li class="timeline__item">
        <time class="timeline__date">5/2025</time>
        <p class="timeline__text">Thank you to all the instructors and participants who made <a href="https://computationalproteomics2025.khoury.northeastern.edu" target="_blank">May Institute 2025</a> a success!</p>
      </li>
    </ol>
  </details>
</section>
