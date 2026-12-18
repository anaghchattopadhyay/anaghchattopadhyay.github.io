---
layout: academic
nav: blog
title: Blog | Anagh Chattopadhyay
permalink: /blog/
---

<h1 class="page-title">{{ site.blog_title }}</h1>
<p class="page-lead">{{ site.blog_tagline }} <a href="{{ '/feed.xml' | relative_url }}">RSS</a></p>

{% include ac-subscribe.html %}

{% if site.posts.size == 0 %}
<p class="muted" style="margin-top:32px">First posts coming soon.</p>
{% else %}

<div class="blog-layout">
<div class="blog-main">
{% assign by_year = site.posts | group_by_exp: "post", "post.date | date: '%Y'" %}
{% for year in by_year %}
<section class="post-year">
  <h2>{{ year.name }}</h2>
  <ul class="post-list">
    {% for post in year.items %}
    <li data-tags="{% for tag in post.tags %}{{ tag | slugify }} {% endfor %}">
      <span class="date">{{ post.date | date: "%b %-d" }}</span>
      <div>
        <a class="post-link" href="{{ post.url | relative_url }}">{{ post.title }}</a>
        {% if post.subtitle %}<div class="post-sub">{{ post.subtitle }}</div>{% endif %}
        {% if post.tags.size > 0 %}<div class="post-tags">{% for tag in post.tags %}<a href="#{{ tag | slugify }}">{{ tag }}</a>{% unless forloop.last %} &middot; {% endunless %}{% endfor %}</div>{% endif %}
      </div>
    </li>
    {% endfor %}
  </ul>
</section>
{% endfor %}
<p class="muted topic-empty" hidden>No posts on this topic yet.</p>
</div>

{% if site.tags.size > 0 %}
<aside class="blog-side" id="topics" aria-label="Topics">
  <h2>Topics</h2>
  <ul class="topic-list">
    <li><a href="#all" data-topic="" class="active">All posts <span class="count">{{ site.posts.size }}</span></a></li>
    {% assign tags_sorted = site.tags | sort %}
    {% for tag in tags_sorted %}
    <li><a href="#{{ tag[0] | slugify }}" data-topic="{{ tag[0] | slugify }}">{{ tag[0] }} <span class="count">{{ tag[1].size }}</span></a></li>
    {% endfor %}
  </ul>
</aside>
{% endif %}
</div>

<script>
(function () {
  var links = document.querySelectorAll('.topic-list a');
  var items = document.querySelectorAll('.post-list li');
  var years = document.querySelectorAll('.post-year');
  var empty = document.querySelector('.topic-empty');
  function apply() {
    var topic = decodeURIComponent(location.hash.replace('#', ''));
    var known = false;
    links.forEach(function (a) { if (a.dataset.topic === topic) known = true; });
    if (!known) topic = '';
    var shown = 0;
    items.forEach(function (li) {
      var on = !topic || (' ' + li.dataset.tags).indexOf(' ' + topic + ' ') > -1;
      li.hidden = !on; if (on) shown++;
    });
    years.forEach(function (y) { y.hidden = !y.querySelector('li:not([hidden])'); });
    links.forEach(function (a) { a.classList.toggle('active', a.dataset.topic === topic); });
    if (empty) empty.hidden = shown > 0;
  }
  window.addEventListener('hashchange', apply);
  apply();
})();
</script>

{% endif %}
