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

{% assign by_year = site.posts | group_by_exp: "post", "post.date | date: '%Y'" %}
{% for year in by_year %}
<section class="post-year">
  <h2>{{ year.name }}</h2>
  <ul class="post-list">
    {% for post in year.items %}
    <li>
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

{% if site.tags.size > 0 %}
<section id="topics">
  <h2>Topics</h2>
  {% assign tags_sorted = site.tags | sort %}
  {% for tag in tags_sorted %}
  <h3 id="{{ tag[0] | slugify }}">{{ tag[0] }}</h3>
  <ul class="compact">
    {% for post in tag[1] %}
    <li><span class="date">{{ post.date | date: "%b %Y" }}</span><span><a href="{{ post.url | relative_url }}">{{ post.title }}</a></span></li>
    {% endfor %}
  </ul>
  {% endfor %}
</section>
{% endif %}

{% endif %}
